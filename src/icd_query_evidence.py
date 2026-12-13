"""Conservative count interpretation of immutable PubMed responses.

Only a zero with the exact no-items notice, no errors, empty ID sample and
equivalent explicit-field Boolean translation is eligible for analysis.
Never change source status, old plan digests, or raw checkpoint summaries.
"""
import collections as C
import re
import hashlib

FIELDS={"tiab":"tiab","title/abstract":"tiab","mesh terms":"mesh","mesh terms:noexp":"mesh:noexp",
        "publication type":"pt","pt":"pt","date - publication":"dp","pdat":"dp"}
DATE=r'(?:"\d{4}/\d{2}/\d{2}"|\d{4}/\d{2}/\d{2})'
RANGE=re.compile(r"("+DATE+r")\s*(?:\[([^\]]+)\]\s*)?:\s*("+DATE+r")\s*\[([^\]]+)\]",re.I)
ATOM=re.compile(r'("(?:[^"]+)"|[A-Za-z0-9_.*-]+)\s*\[([^\]]+)\]')
BOOL=re.compile(r"(AND|OR|NOT)\b",re.I)
HASH=re.compile(r"^[0-9a-f]{64}$")

def canonical(text):
    if not isinstance(text,str) or not text.strip():raise ValueError("missing expression")
    tokens=[];i=0
    while i<len(text):
        if text[i].isspace():i+=1;continue
        if text[i] in "()":
            tokens.append(text[i]);i+=1;continue
        if (m:=RANGE.match(text,i)):
            if FIELDS.get(m[4].strip().casefold())!="dp" or (m[2] is not None and FIELDS.get(m[2].strip().casefold())!="dp"):raise ValueError("unknown date field")
            tokens.append(("date",m[1].strip('"'),m[3].strip('"')));i=m.end();continue
        if (m:=ATOM.match(text,i)):
            field=FIELDS.get(m[2].strip().casefold())
            if field is None or field=="dp":raise ValueError("unknown term field")
            term=m[1];quoted=term.startswith('"')
            term=" ".join(term.strip('"').split()).casefold()
            # Quote formatting of a single non-wildcard word can differ,
            # but phrase and wildcard matching must not be broadened.
            # NLM documents comma-to-space conversion and explicit-field wildcard syntax.
            # Restrict punctuation normalization to quoted TIAB phrases; never MeSH.
            if field=="tiab" and quoted:
                term=" ".join(term.replace(","," ").split())
            kind="wildcard" if field=="tiab" and re.fullmatch(r"[a-z0-9]{4,}\*",term) else "term" if re.fullmatch(r"[a-z0-9_.-]+",term) else "quoted" if quoted else "bare"
            tokens.append((kind,field,term));i=m.end();continue
        if (m:=BOOL.match(text,i)):
            tokens.append(m[1].upper());i=m.end();continue
        raise ValueError("unsupported query translation syntax")
    pos=0
    # PubMed processes Boolean operators from left to right. Do not apply
    # conventional AND-before-OR precedence. Flatten same-operator groups only.
    def combine(op,a,b):
        if op=="NOT":return ("NOT",a,b)
        args=[]
        for x in (a,b):
            args.extend(x[1] if x[0]==op else [x])
        unique=sorted(set(args),key=repr)
        return unique[0] if len(unique)==1 else (op,tuple(unique))
    def primary():
        nonlocal pos
        if pos>=len(tokens):raise ValueError("incomplete expression")
        x=tokens[pos];pos+=1
        if x=="(":
            v=expression()
            if pos>=len(tokens) or tokens[pos]!=")":raise ValueError("unbalanced query")
            pos+=1;return v
        if not isinstance(x,tuple):raise ValueError("expected explicit field term")
        return x
    def expression():
        nonlocal pos
        a=primary()
        while pos<len(tokens) and tokens[pos] in ("AND","OR","NOT"):
            op=tokens[pos];pos+=1;a=combine(op,a,primary())
        return a
    result=expression()
    if pos!=len(tokens):raise ValueError("trailing tokens")
    return result

def only_no_items(warnings,errors):
    """The actual ESearch payload includes empty arrays for warning categories.
    Reject any unknown field or nonempty phrase warning. Do not erase raw data.
    """
    if not isinstance(warnings,dict) or errors!={}:
        return False
    if not set(warnings)<={"outputmessages","phrasesignored","quotedphrasesnotfound"}:
        return False
    return (warnings.get("outputmessages")==["No items found."] and
            all(warnings.get(k,[])==[] for k in ("phrasesignored","quotedphrasesnotfound")))

def classify(row,query=None,allow_zero=True):
    if not row:return "missing",None
    n=row.get("count")
    if type(n) is not int or n<0:return "invalid_count_or_source_hold",None
    if row.get("status")=="ok":return "source_clean",n
    if row.get("status")!="query_warning":return "source_hold",None
    if not only_no_items(row.get("warnings"),row.get("query_errors")):
        return "query_warning_requires_review",None
    if n!=0 or row.get("sample_pmids")!=[]:
        return "zero_notice_inconsistent",None
    q=query if query is not None else row.get("query")
    if not isinstance(q,str) or (row.get("query") is not None and row["query"]!=q):
        return "zero_notice_query_identity_review",None
    if not isinstance(row.get("response_sha256"),str) or not HASH.fullmatch(row["response_sha256"]):
        return "zero_notice_response_identity_review",None
    h=row.get("query_sha256")
    if h is not None and h!=hashlib.sha256(q.encode("utf-8")).hexdigest():
        return "zero_notice_query_identity_review",None
    try:equivalent=canonical(q)==canonical(row.get("query_translation"))
    except (ValueError,RecursionError):equivalent=False
    if not equivalent:return "zero_notice_translation_review",None
    if not allow_zero:return "zero_notice_excluded_strict_sensitivity",None
    return "zero_hits_exact_translation",0

def analysis_count(row,query=None,allow_zero=True):
    return classify(row,query,allow_zero)[1]

def plan_count(row,original,records,allow_zero=True):
    """Reuse archive counts by original policy; interpret only actual raw records."""
    from icd_staged_expansion import result_count
    v=result_count(row,original,records)
    if v is not None:return v,"archive_clean_reuse" if row["reconciliation_status"]=="archive_clean_reuse_review" else "source_clean"
    status=row["reconciliation_status"]
    hit=original.get((row["code"],row["query"])) if status=="existing_checkpoint_plan" else records.get(row["query_sha256"]) if status=="no_archived_match" else None
    quality,v=classify(hit,row["query"],allow_zero)
    return v,quality

def audit(done,state):
    pools={"initial":list(done.values()),"mapped":list(state.get("records",{}).values()),
           "literal":list(state.get("literal_records",{}).values()),"repair":list(state.get("repair_records",{}).values()),
           "atlas":list(state.get("atlas_records",{}).values()),"subtype":list(state.get("subtype_records",{}).values()),"repair_followup":list(state.get("repair_followup_records",{}).values()),"coverage":list(state.get("coverage_records",{}).values())}
    rows=[];summaries={}
    for pool,records in pools.items():
        counts=C.Counter()
        for r in records:
            quality,n=classify(r);counts[quality]+=1
            if r["status"]=="query_warning":
                rows.append({"pool":pool,"code":r["code"],"query":r["query"],
                    "query_sha256":hashlib.sha256(r["query"].encode("utf-8")).hexdigest(),
                    "response_sha256":r.get("response_sha256"),"raw_status":r["status"],
                    "raw_count":r.get("count"),"warnings":r.get("warnings"),"query_errors":r.get("query_errors"),
                    "query_translation":r.get("query_translation"),"analysis_count":n,"quality":quality})
        usable=counts["source_clean"]+counts["zero_hits_exact_translation"]
        summaries[pool]={"returned":len(records),"raw_clean":sum(r["status"]=="ok" for r in records),
            "raw_warnings":sum(r["status"]=="query_warning" for r in records),
            "accepted_zero_notices":counts["zero_hits_exact_translation"],"analysis_usable":usable,
            "analysis_hold":len(records)-usable,"quality_counts":dict(counts)}
    return {"summary":{"policy_version":"explicit_boolean_zero_v3","pools":summaries,
         "accepted_zero_notices":sum(x["accepted_zero_notices"] for x in summaries.values()),
         "analysis_usable":sum(x["analysis_usable"] for x in summaries.values()),
         "analysis_hold":sum(x["analysis_hold"] for x in summaries.values()),
         "validated_novelty":0,"new_pubmed_requests":0},"warning_rows":rows}
