"""A bounded PMID corpus, with one shared serialized PubMed collection workflow."""
import argparse, collections as C, datetime as dt, hashlib, json, os, re, time
import urllib.request, urllib.parse, urllib.error, xml.etree.ElementTree as ET
from http import HTTPStatus
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from icd_checkpoint_collect import in_window, make_tasks, digest, restore, check_resume, sample_ids, reconcile as source_reconcile
from icd_abstract_review import parse_xml, PATTERNS
from icd_biological_review import CUES, TISSUES
from icd_literature_evidence import identifiers
from icd_paper_priority import groups_from_gaps, choose_pending, progress as priority_progress
from icd_paper_structure import extract as extract_research_structure
from icd_abstract_backfill import choose_incremental,pending_learning,apply_record,eligible_backfill,progress as backfill_progress

ARCHIVE=Path("migration/evidence/48296872962/icd-abstract-review-pilot/abstract_review.json")
MAX_IDS=1200
BATCH=20
MAX_ENRICH_SECONDS=360
MAX_OFFLINE_WORKERS=4
_ANNOTATION_POOL=None

def annotation_workers():
    n=int(os.environ.get("ICD_OFFLINE_ANNOTATION_WORKERS","1"))
    if not 1<=n<=MAX_OFFLINE_WORKERS:raise ValueError("invalid offline annotation worker count")
    return n

def annotate_records(records):
    # Workers receive already downloaded, identity-checked records only.
    # They never make PubMed requests or write checkpoints.
    if _ANNOTATION_POOL is None:return [annotate(r) for r in records]
    return list(_ANNOTATION_POOL.map(annotate,records))
def write(path,obj):
    tmp=path.with_suffix(path.suffix+".tmp")
    tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    tmp.replace(path)
def hash_text(text):return hashlib.sha256(text.encode()).hexdigest()
def hits(text,rules):return sorted(k for k,v in rules.items() if re.search(v,text,re.I))
def archive_index(packets):
    index={}
    for packet in packets:
        for group in packet["papers"]:
            for r in group["records"]:
                pmid=str(r.get("pmid") or "")
                if not pmid.isdigit():continue
                entry=index.setdefault(pmid,{"pmid":pmid,"archived_titles":[],"archived_dois":[],"links":[],"archived_method_cues":[]})
                if r["title"] not in entry["archived_titles"]:entry["archived_titles"].append(r["title"])
                if r.get("doi") and r["doi"] not in entry["archived_dois"]:entry["archived_dois"].append(r["doi"])
                entry["links"].append({"code":packet["code"],"question":packet["question"],"source":"archived_abstract_review"})
                entry["archived_method_cues"]=sorted(set(entry["archived_method_cues"])|{k for k,v in r["method_term_cues"].items() if v})
    return index
def add_checkpoint(index,done):
    for r in done.values():
        if r["status"]!="ok" or "sample_pmids" not in r:continue
        ids=sample_ids({"idlist":r["sample_pmids"]},r["count"])
        for pmid in ids:
            entry=index.setdefault(pmid,{"pmid":pmid,"archived_titles":[],"archived_dois":[],"links":[],"archived_method_cues":[]})
            entry["links"].append({"code":r["code"],"metric":r["metric"],"kind":r["kind"],
                "query_sha256":hash_text(r["query"]),"source":"checkpoint_pmid_sample","sample_complete":r["sample_complete"]})
    return index
LIMITATIONS={
    "small_sample":r"\bsmall sample(?: size)?\b",
    "validation_needed":r"\b(?:requires? validation|further validation|independent validation needed)\b",
    "future_research":r"\b(?:further studies|future research|additional studies)\b",
    "observational_design":r"\b(?:observational study|cross.sectional study|retrospective study)\b",
    "confounding":r"\b(?:residual confounding|unmeasured confound\w*)\b",
    "generalizability":r"\b(?:limited generalizability|limited generalisability|generalizability is limited)\b",
}
def annotate(r):
    title=r["title"];abstract=" ".join(s["text"] for s in r["abstract_sections"])
    return {"pmid":r["pmid"],"doi":r["doi"],"title":title,"abstract_available":bool(abstract),
        "abstract_sha256":hash_text(abstract) if abstract else None,
        "research_structure":extract_research_structure(r),
        "title_mechanism_cues":hits(title,CUES),"abstract_mechanism_cues":hits(abstract,CUES),
        "title_tissue_cues":hits(title,TISSUES),"abstract_tissue_cues":hits(abstract,TISSUES),
        "method_term_cues":hits(title+" "+abstract,PATTERNS),
        "limitation_term_cues":hits(abstract,LIMITATIONS),
        "publication_types":r["publication_types"],"mesh":r["mesh"],
        "source":"https://pubmed.ncbi.nlm.nih.gov/"+r["pmid"]+"/",
        "mechanism_validated":False,"disease_scope_validated":False,"novelty_validated":False}
class BatchIdentityError(ValueError):
    def __init__(self,category,ids,received):
        super().__init__(category)
        self.details={"category":category,"requested_pmids":list(ids),"received_pmids":list(received)}

def decode_batch(raw,ids):
    """Accept only identity-checked PubMed records; never count a missing ID as retrieved."""
    root=ET.fromstring(raw)
    if root.tag!="PubmedArticleSet" or any(x.tag not in {"PubmedArticle","PubmedBookArticle"} for x in root) or root.find(".//ERROR") is not None:
        raise ValueError("unexpected XML")
    records=parse_xml(raw)
    def xt(element):return "".join(element.itertext()).strip() if element is not None else ""
    # Book/chapter records have a different XML layout from journal articles.
    for item in root.findall("PubmedBookArticle"):
        doc=item.find("BookDocument")
        if doc is None:raise ValueError("invalid book document")
        pmid=xt(doc.find("PMID"))
        if not pmid.isdigit() or int(pmid)<=0:raise ValueError("invalid book PMID")
        doi=next((xt(x) for x in doc.findall("ArticleIdList/ArticleId") if x.get("IdType")=="doi"),"")
        records.append({"pmid":pmid,"doi":doi,
            "title":xt(doc.find("ArticleTitle")) or xt(doc.find("Book/BookTitle")),
            "abstract_sections":[{"label":x.get("Label",""),"text":xt(x)} for x in doc.findall("Abstract/AbstractText")],
            "publication_types":[xt(x) for x in doc.findall("PublicationType")],
            "mesh":[]})
    received=[r["pmid"] for r in records]
    if not received:raise BatchIdentityError("efetch_empty_batch",ids,received)
    if len(received)!=len(set(received)):raise BatchIdentityError("efetch_duplicate_pmid",ids,received)
    if not set(received)<=set(ids):raise BatchIdentityError("efetch_unrequested_pmid",ids,received)
    missing=[x for x in ids if x not in set(received)]
    stamp=dt.datetime.now(dt.timezone.utc).isoformat()
    sha=hashlib.sha256(raw).hexdigest()
    journals={}
    for article in root.findall("PubmedArticle"):
        med=article.find("MedlineCitation")
        if med is not None:
            journals[xt(med.find("PMID"))]={"journal_title":xt(med.find("Article/Journal/Title")),"journal_issn":xt(med.find("Article/Journal/ISSN")),"journal_issn_linking":xt(med.find("MedlineJournalInfo/ISSNLinking"))}
    return {"records":[r|journals.get(r["pmid"],{})|{"retrieved_at":stamp,"response_sha256":sha} for r in annotate_records(records)],
            "missing_pmids":missing,"response_sha256":sha,"retrieved_at":stamp}

def validate_request_ids(ids):
    if (not isinstance(ids,(list,tuple)) or not 1<=len(ids)<=BATCH or
        any(not isinstance(x,str) or not x.isascii() or not x.isdecimal() or int(x)<=0 for x in ids)
        or len(set(ids))!=len(ids)):
        raise ValueError("invalid EFetch request identities")
    return list(ids)

def batch_sha256(ids):
    return hash_text(",".join(validate_request_ids(ids)))

class EFetchHTTPError(ValueError):
    """A source hold with bounded, non-secret diagnostics; no retry."""
    def __init__(self,ids,error):
        code=error.code
        try:reason=HTTPStatus(code).phrase
        except ValueError:reason="Source error"
        super().__init__(f"HTTP Error {code}: {reason}")
        headers=error.headers or {}
        details={"category":f"http_{code}","http_status":code,"requested_pmids":list(ids),
            "request_batch_sha256":batch_sha256(ids),
            "retry_after_present":headers.get("Retry-After") is not None,
            "response_prefix_sha256":None,"response_prefix_bytes":None,
            "response_prefix_truncated":None,"source_body_category":"unavailable"}
        # Never retain arbitrary response text, URLs, headers or credentials.
        # Limit the read, preserve only a digest and conservative notice category.
        try:
            raw=error.read(4097)
            prefix=raw[:4096]
            message=prefix.decode("utf-8",errors="replace").casefold()
            category=("rate_limit_notice" if any(x in message for x in ("rate limit","too many requests","api rate limit")) else
                "access_denied_notice" if any(x in message for x in ("access denied","forbidden","blocked")) else
                "invalid_identifier_notice" if any(x in message for x in ("invalid uid","invalid id","invalid pmid")) else
                "bad_request_notice" if "bad request" in message else "unclassified_response")
            details.update(response_prefix_sha256=hashlib.sha256(prefix).hexdigest(),
                response_prefix_bytes=len(prefix),response_prefix_truncated=len(raw)>4096,
                source_body_category=category)
        except (OSError,ValueError,TypeError,AttributeError):pass
        self.details=details

def planned_batches(selected,reviewed=()):
    # A reviewed request must be replayed intact, even if shorter than BATCH.
    # No request splitting, alternate endpoints, or new IDs in that first call.
    selected=list(selected)
    if reviewed:
        reviewed=validate_request_ids(reviewed)
        if selected[:len(reviewed)]!=reviewed:raise ValueError("reviewed EFetch batch order changed")
        yield reviewed
        selected=selected[len(reviewed):]
    for i in range(0,len(selected),BATCH):yield selected[i:i+BATCH]

def request(ids):
    ids=validate_request_ids(ids)
    if not in_window():raise RuntimeError("outside_ncbi_window")
    params={"db":"pubmed","id":",".join(ids),"retmode":"xml","tool":"ICDResearchEvidence"}
    if os.environ.get("NCBI_EMAIL"):params["email"]=os.environ["NCBI_EMAIL"]
    time.sleep(1.2)
    if not in_window():raise RuntimeError("outside_ncbi_window")
    url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"+urllib.parse.urlencode(params)
    req=urllib.request.Request(url,headers={"User-Agent":"ICDResearchEvidence/1.0"})
    try:
        with urllib.request.urlopen(req,timeout=45) as f:raw=f.read(8000001)
    except urllib.error.HTTPError as e:
        raise EFetchHTTPError(ids,e) from e
    if len(raw)>8000000:raise ValueError("oversized efetch")
    return decode_batch(raw,ids)
def corpus_digest(index,plan_digest):
    return hash_text(json.dumps({"plan":plan_digest,"ids":sorted(index)},sort_keys=True,separators=(",",":")))
def load_state(path,h,index,legacy_h=None):
    current=set(index)
    if not path.exists():return {"version":2,"plan_sha256":h,"known_ids":sorted(current),"stop":"new","records":{}}
    s=json.loads(path.read_text())
    if not set(s["records"])<=current:raise ValueError("paper records missing from current index")
    if any(k!=r["pmid"] for k,r in s["records"].items()):raise ValueError("paper identity mismatch")
    if s["stop"] not in {"new","in_flight","source_stop","outside_ncbi_window","batch_limit","complete","complete_or_review_hold"}:
        raise ValueError("invalid paper stop reason")
    if s.get("version")==2:
        if s["plan_sha256"]!=h:raise ValueError("paper plan mismatch")
        prior=s["known_ids"]
        if len(prior)!=len(set(prior)) or not set(s["records"])<=set(prior) or not set(prior)<=current:
            raise ValueError("paper index shrank or is inconsistent")
    elif "version" not in s and legacy_h is not None and s["plan_sha256"]==legacy_h:
        # Legacy state was bound to the exact initial corpus. Only migrate that exact digest.
        s["version"]=2;s["plan_sha256"]=h
    else:raise ValueError("unrecognized paper checkpoint lineage")
    unresolved=s.setdefault("unresolved_pmids",{})
    if not isinstance(unresolved,dict) or not set(unresolved)<=current or set(unresolved)&set(s["records"]):raise ValueError("unresolved PMID lineage mismatch")
    holds=s.setdefault("structure_review_pmids",{})
    if not isinstance(holds,dict) or not set(holds)<=set(s["records"]):raise ValueError("structure backfill lineage mismatch")
    s["known_ids"]=sorted(current)
    if s["stop"] in {"complete","complete_or_review_hold"} and (len(s["records"])+len(unresolved)<len(current) or eligible_backfill(s["records"],holds)):s["stop"]="batch_limit"
    return s
def enrich(index,h,path,scheduled,legacy_h=None,priority_groups=None,discovery_groups=()):
    prior=json.loads(path.read_text()) if path.exists() else {}
    s=load_state(path,h,index,legacy_h)
    if scheduled and s["stop"] in {"in_flight","source_stop"}:return s,0
    unresolved=s.setdefault("unresolved_pmids",{})
    holds=s.setdefault("structure_review_pmids",{})
    order=lambda x:(not bool(index[x]["archived_titles"]),int(x))
    pending=[x for x in sorted(index,key=order) if x not in s["records"] and x not in unresolved]
    # Preserve the original order for the reviewed legacy identity mismatch.
    # Explicit manual review is still required; do not automatically retry.
    previous=[]
    if not scheduled and prior.get("stop")=="source_stop" and prior.get("source_error")=="incomplete or duplicate efetch":
        old=set(prior.get("known_ids",[]))
        previous=[x for x in pending if x in old][:BATCH]
        s["reviewed_legacy_failed_batch"]=previous
    elif not scheduled and prior.get("stop") in {"source_stop","in_flight"}:
        saved=prior.get("in_flight_pmids",[])
        if saved:
            previous=validate_request_ids(saved)
            if not set(previous)<=set(pending)|eligible_backfill(s["records"],holds):
                raise ValueError("reviewed EFetch batch no longer entirely eligible")
            s["reviewed_resume_batch"]={"pmids":previous,"request_batch_sha256":batch_sha256(previous),
                "prior_stop":prior["stop"],"prior_source_diagnostic":prior.get("source_diagnostic")}
    carryover=s.get("learning_carryover_pmids",[])
    prior_known_ids=prior.get("known_ids")
    pending,selection=choose_incremental(index,s["records"],unresolved,holds,priority_groups or [],MAX_IDS,previous,discovery_groups,carryover,prior_known_ids)
    q=pending_learning(index,s["records"],unresolved,holds,carryover)
    s["learning_carryover_pmids"]=list(dict.fromkeys(q["carryover_pmids"]+pending))
    s["last_priority_selection"]=selection
    new_before=set(q["metadata_pending_pmids"])
    fresh=new_before-set(prior_known_ids) if prior_known_ids is not None else set()
    backfill_before=set(q["abstract_backfill_pending_pmids"])
    s["last_learning_batch"]={"selected":len(pending),"newly_indexed_enriched":0,
        "older_pending_enriched":0,"abstract_backfill_completed":0,"new_review_holds":0,
        "unattempted_or_unresolved_selection":len(pending)}
    attempts=0
    start=time.monotonic()
    s.pop("paper_batch_stop_reason",None)
    for batch in planned_batches(pending[:MAX_IDS],previous):
        if not in_window():
            # A closed window before a reviewed request must not release its hold.
            s["stop"]=prior["stop"] if not attempts and prior.get("stop") in {"source_stop","in_flight"} else "outside_ncbi_window"
            break
        # Keep the existing serial request count and elapsed-time budgets.
        if attempts>=(MAX_IDS+BATCH-1)//BATCH:
            s["stop"]="batch_limit";s["paper_batch_stop_reason"]="request_budget";break
        if attempts and time.monotonic()-start>=MAX_ENRICH_SECONDS:
            s["stop"]="batch_limit";s["paper_batch_stop_reason"]="elapsed_budget";break
        s["stop"]="in_flight";s["in_flight_pmids"]=batch
        s.pop("source_error",None);s.pop("source_diagnostic",None)
        write(path,s)
        attempts+=1
        try:answer=request(batch)
        except (BatchIdentityError,EFetchHTTPError) as e:
            s["stop"]="source_stop";s["source_error"]=str(e);s["source_diagnostic"]=e.details;break
        except RuntimeError as e:
            if str(e)=="outside_ncbi_window" and attempts==1 and previous and batch==previous and prior.get("stop") in {"source_stop","in_flight"}:
                s["stop"]=prior["stop"]
                for k in ("source_error","source_diagnostic"):
                    if k in prior:s[k]=prior[k]
            else:
                s["stop"]="outside_ncbi_window" if str(e)=="outside_ncbi_window" else "source_stop"
                if s["stop"]=="source_stop":s["source_error"]=str(e)
            break
        except (OSError,ValueError,KeyError,TypeError,AttributeError,ET.ParseError) as e:
            s["stop"]="source_stop";s["source_error"]=str(e);break
        for r in answer["records"]:apply_record(s["records"],holds,r)
        missing=answer["missing_pmids"]
        for pmid in missing:
            target=holds if pmid in s["records"] else unresolved
            target[pmid]={"reason":"requested_but_not_returned_review_required",
                "response_sha256":answer["response_sha256"],"retrieved_at":answer["retrieved_at"],
                "requested_pmids":batch}
        returned={r["pmid"] for r in answer["records"]}
        finished_backfill=(returned&backfill_before)-eligible_backfill({p:s["records"][p] for p in returned&backfill_before},holds)-set(holds)
        stats=s["last_learning_batch"]
        stats["newly_indexed_enriched"]+=len(returned&fresh)
        stats["older_pending_enriched"]+=len(returned&(new_before-fresh))
        stats["abstract_backfill_completed"]+=len(finished_backfill)
        stats["new_review_holds"]+=len((set(batch)&set(holds))|set(missing))
        stats["unattempted_or_unresolved_selection"]-=len(batch)
        batch_set=set(batch)
        s["learning_carryover_pmids"]=[p for p in s["learning_carryover_pmids"] if p not in batch_set]
        s.pop("source_error",None);s.pop("source_diagnostic",None);s.pop("in_flight_pmids",None)
        # Small valid partial responses retain all verified records and isolate
        # missing IDs from future automatic requests. Larger missing batches
        # stop for manual source review; no immediate or automatic retry.
        if len(missing)>max(1,len(batch)//10):
            s["stop"]="source_stop";s["source_error"]="efetch_large_partial_batch"
            s["source_diagnostic"]={"category":"efetch_large_partial_batch","requested_pmids":batch,"missing_pmids":missing}
            write(path,s);break
        s["stop"]="batch_limit";write(path,s)
    else:
        complete=len(s["records"])+len(unresolved)==len(index) and not eligible_backfill(s["records"],holds)
        s["stop"]=("complete_or_review_hold" if unresolved or holds else "complete") if complete else "batch_limit"
        if not complete:s["paper_batch_stop_reason"]="id_budget"
    write(path,s)
    return s,attempts
def coverage_profiles(manifest,index,records):
    by_code=C.defaultdict(set)
    for pmid,entry in index.items():
        for link in entry["links"]:by_code[link["code"]].add(pmid)
    if not set(by_code)<={r["code"] for r in manifest["rows"]}:raise ValueError("unknown ICD paper link")
    profiles=[]
    for row in manifest["rows"]:
        ids=by_code.get(row["code"],set());enriched=ids & set(records)
        profiles.append({"code":row["code"],"label":row["label"],"chapter":row["chapter"],
            "sampled_pmids":len(ids),"enriched_pmids":len(enriched),
            "abstracts_available":sum(records[x]["abstract_available"] for x in enriched),
            "limitation_cue_pmids":sum(bool(records[x].get("limitation_term_cues")) for x in enriched),
            "status":"sample_review_required" if ids else "not_sampled",
            "validated_novelty":False,"validated_mechanism":False})
    linked=len(by_code)
    if linked!=sum(r["sampled_pmids"]>0 for r in profiles):raise ValueError("ICD coverage count mismatch")
    return profiles,linked

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--plan",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True);p.add_argument("--live",action="store_true");p.add_argument("--scheduled",action="store_true")
    p.add_argument("--rebuild-only",action="store_true",help="Reconstruct derived outputs from validated saved checkpoints; no source calls or state release")
    a=p.parse_args();out=a.output
    if a.rebuild_only:
        a.live=True
        if not (out/"paper_checkpoint.json").is_file():raise ValueError("rebuild requires saved paper checkpoint")
    packets=json.loads(ARCHIVE.read_text());index=archive_index(packets)
    archived=len(index)
    if archived!=54:raise ValueError("archived sample identity changed")
    tasks=make_tasks(a.plan);h=digest(tasks);summary=json.loads((out/"summary.json").read_text())
    done=restore(out/"checkpoint.jsonl",tasks,h)
    if a.live:check_resume(summary,tasks,h,done)
    elif summary["stop"]!="dry_run":raise ValueError("expected dry run")
    add_checkpoint(index,done)
    initial_ids=len(index)
    legacy_h=corpus_digest(index,h)
    # Revalidate the expansion checkpoint against the exact frozen query plan.
    from icd_staged_expansion import plan_rows,plan_hash,get_state
    work=out/"expansion"
    rows=plan_rows([json.loads(line) for line in (work/"query_reconciliation.jsonl").read_text().splitlines()])
    eh=plan_hash(rows,h)
    expansion_summary=json.loads((work/"expansion_summary.json").read_text())
    if expansion_summary["plan_sha256"]!=eh:raise ValueError("expansion summary lineage mismatch")
    expansion=get_state(work/"checkpoint.json",eh,rows)
    if len(expansion["records"])!=expansion_summary["new_queries_returned"]:raise ValueError("expansion summary count mismatch")
    metric_by={r["query_sha256"]:";".join(r["metrics"]) for r in rows}
    extra={k:r|{"kind":"expansion","metric":metric_by[k]} for k,r in expansion["records"].items()}
    add_checkpoint(index,extra)
    from icd_literal_collection import restore_plan,append_index,summary as literal_summary,analyze_pool
    literal=restore_plan(work,expansion,tasks,rows,h)
    if literal_summary(literal,expansion)!=expansion_summary.get("literal_extension",literal_summary(None,{})):
        raise ValueError("literal extension summary mismatch")
    append_index(index,literal,expansion)
    from icd_repair_collection import restore as restore_repair,append_index as append_repair,summarize as repair_summary
    repair=restore_repair(expansion,tasks,rows,literal,h)
    if repair_summary(repair,expansion)!=expansion_summary.get("repair_discovery",repair_summary(None,{})):
        raise ValueError("repair summary mismatch")
    append_repair(index,repair,expansion)
    from icd_atlas_collection import restore as restore_atlas,old_hashes,summarize as atlas_summary,append_index as append_atlas
    atlas=restore_atlas(expansion,h,old_hashes(tasks,rows,literal,repair))
    if atlas_summary(atlas,expansion)!=expansion_summary.get("atlas_discovery",atlas_summary(None,{})):
        raise ValueError("atlas discovery summary mismatch")
    append_atlas(index,atlas,expansion)
    from icd_subtype_collection import restore as restore_subtype,hashes as subtype_hashes,summarize as subtype_summary,append_index as append_subtype,groups as subtype_groups
    subtype=restore_subtype(expansion,h,subtype_hashes(tasks,rows,literal,repair,atlas))
    if subtype_summary(subtype,expansion)!=expansion_summary.get('subtype_discovery',subtype_summary(None,{})):
        raise ValueError('subtype discovery summary mismatch')
    append_subtype(index,subtype,expansion)
    from icd_repair_followup_collection import restore as restore_followup,prior_hashes as followup_hashes,archive_hashes as followup_archive,summarize as followup_summary,append_index as append_followup
    fm=json.loads(Path('migration/evidence/48265583773/full-icd-manifest/manifest.json').read_text())
    followup=restore_followup(expansion,repair,followup_hashes(tasks,rows,literal,repair,atlas,subtype),followup_archive(fm) if repair else set())
    if followup_summary(followup,repair,expansion)!=expansion_summary.get('repair_followup_discovery',followup_summary(None,None,{})):
        raise ValueError('repair followup summary mismatch')
    append_followup(index,followup,expansion)
    from icd_coverage_collection import restore as restore_coverage,previous_hashes as coverage_hashes,summarize as coverage_summary,append_index as append_coverage
    coverage=restore_coverage(expansion,subtype,rows,fm,coverage_hashes(followup_hashes(tasks,rows,literal,repair,atlas,subtype),followup),followup_archive(fm) if repair else set())
    coriginal={(r["code"],r["query"]):r for r in done.values()}
    if coverage_summary(coverage,expansion,coriginal)!=expansion_summary.get("coverage_discovery",coverage_summary(None,{},{})):
        raise ValueError("coverage summary mismatch")
    append_coverage(index,coverage,expansion)
    stable_h=hash_text(h+":"+eh)
    write(out/"paper_index.json",list(index.values()))
    title_rows=[]
    for r in index.values():
        for title in r["archived_titles"]:
            title_rows.append({"pmid":r["pmid"],"title":title,"mechanism_title_cues":hits(title,CUES),
                "tissue_title_cues":hits(title,TISSUES),"archived_method_cues":r["archived_method_cues"],
                "validated":False})
    write(out/"archived_paper_title_cues.json",title_rows)
    # Derive priorities from the same reviewed, exact-query count analysis.
    # Import lazily to avoid circular imports in the analysis modules.
    from icd_precision_gap_live import analyze,initial_data,expansion_data
    manifest=json.loads(Path("migration/evidence/48265583773/full-icd-manifest/manifest.json").read_text())
    labels={r["code"]:r for r in manifest["rows"]}
    pilot=analyze(initial_data(tasks,done),labels)
    original={(r["code"],r["query"]):r for r in done.values()}
    from icd_research_intelligence import question_data,analyze_questions,priority_adapter
    precision=expansion_data(rows,original,expansion["records"])
    expanded_gaps=analyze(precision,labels)
    questions=analyze_questions(question_data(rows,original,expansion["records"]),precision,labels)
    literal_tech,literal_questions=analyze_pool(literal,expansion,labels)
    priority_groups=groups_from_gaps(index,pilot,expanded_gaps,priority_adapter(questions),literal_tech,priority_adapter(literal_questions))
    path=out/"paper_checkpoint.json";attempts=0
    state=load_state(path,stable_h,index,legacy_h) if a.live else {"records":{},"stop":"dry_run"}
    # Process a bounded PMID batch after each successful count tranche,
    # without waiting for every count query or sending concurrent requests.
    safe_count=summary["stop"] in {"complete","batch_limit"}
    safe_expansion=expansion_summary["stop"] in {"initial_882_incomplete","batch_limit","complete_or_review_hold","outside_ncbi_window"}
    if a.rebuild_only:
        # load_state has already checked plan, identities and monotonic membership.
        # Keep the authoritative paper checkpoint byte-for-byte unchanged so
        # existing holds and newly indexed PMID priority survive the next resume.
        pass
    elif a.live and safe_count and safe_expansion and in_window():
        try:allowed=source_reconcile()
        except (OSError,ValueError,KeyError):allowed=False
        if allowed:
            global _ANNOTATION_POOL
            workers=annotation_workers()
            if workers==1:
                state,attempts=enrich(index,stable_h,path,a.scheduled,legacy_h,priority_groups,subtype_groups(subtype,expansion))
            else:
                with ProcessPoolExecutor(max_workers=workers) as pool:
                    _ANNOTATION_POOL=pool
                    try:
                        state,attempts=enrich(index,stable_h,path,a.scheduled,legacy_h,priority_groups,subtype_groups(subtype,expansion))
                    finally:
                        _ANNOTATION_POOL=None
        elif state["stop"] not in {"source_stop","in_flight"}:state={**state,"stop":"source_reconciliation_required"}
    elif a.live and state["stop"] not in {"source_stop","in_flight"}:state={**state,"stop":"count_phase_incomplete"}
    records=list(state["records"].values())
    unresolved=state.get("unresolved_pmids",{})
    write(out/"paper_derived_evidence.json",records)
    write(out/"paper_unresolved_pmids.json",unresolved)
    structure_holds=state.get("structure_review_pmids",{})
    backfill=backfill_progress(state["records"],structure_holds)
    write(out/"paper_structure_review_holds.json",structure_holds)
    priority=priority_progress(priority_groups,state["records"],unresolved)
    learning=pending_learning(index,state["records"],unresolved,structure_holds,state.get("learning_carryover_pmids",[]))
    learning["last_batch"]=state.get("last_learning_batch")
    write(out/"pending_learning_queue.json",learning)
    write(out/"paper_priority_queue.json",{"progress":priority,"groups":priority_groups,"last_selection":state.get("last_priority_selection")})
    # DOI aliases are recorded separately. Multiple PMIDs for one DOI are a review flag,
    # not a license to erase a publication or merge distinct records.
    doi_index=C.defaultdict(set);doi_by_pmid=C.defaultdict(set)
    for pmid,entry in index.items():
        dois=entry["archived_dois"]+([state["records"][pmid].get("doi")] if pmid in state["records"] else [])
        for doi in dois:
            for ident in identifiers({"doi":doi}):
                if ident.startswith("doi:"):
                    doi_index[ident[4:]].add(pmid);doi_by_pmid[pmid].add(ident[4:])
    doi_rows=[{"doi":doi,"pmids":sorted(ids),"identity_review_required":len(ids)>1} for doi,ids in sorted(doi_index.items())]
    write(out/"doi_index.json",doi_rows)
    identity_conflicts=[{"pmid":p,"dois":sorted(ds)} for p,ds in sorted(doi_by_pmid.items()) if len(ds)>1]
    write(out/"paper_identity_conflicts.json",identity_conflicts)
    manifest=json.loads(Path("migration/evidence/48265583773/full-icd-manifest/manifest.json").read_text())
    profiles,linked=coverage_profiles(manifest,index,state["records"])
    assert len(profiles)==2090
    if not a.live:assert archived==54 and linked==3 and len(index)==54
    write(out/"icd_paper_coverage.json",profiles)
    s={"archived_unique_pmids":archived,"unique_pmid_index":len(index),"additional_sampled_pmids":len(index)-archived,
       "linked_icd_codes":linked,"initial_phase_pmids":initial_ids,"additional_expansion_pmids":len(index)-initial_ids,
       "unique_doi_aliases":len(doi_rows),"doi_multiple_pmid_review":sum(r["identity_review_required"] for r in doi_rows),
       "pmid_multiple_doi_review":len(identity_conflicts),"icd_coverage_rows":len(profiles),
       "limitation_cue_records":sum(bool(r.get("limitation_term_cues")) for r in records),"archived_title_cues":sum(bool(r["mechanism_title_cues"]) for r in title_rows),
       "paper_records_enriched":len(records),"unresolved_pmids":len(unresolved),"pending_pmids":len(index)-len(records)-len(unresolved),"abstracts_available":sum(r["abstract_available"] for r in records),
       "abstract_mechanism_cue_records":sum(bool(r["abstract_mechanism_cues"]) for r in records),
       "candidate_priority":priority,**backfill,"efetch_attempts":attempts,
       "incremental_learning_queue":learning["summary"],"last_learning_batch":learning["last_batch"],
       "offline_rebuild_only":a.rebuild_only,
       "collection_source_stop":expansion_summary["stop"] if a.rebuild_only else None,
       "offline_annotation_workers_configured":annotation_workers() if a.live and not a.rebuild_only else 1,
       "efetch_max_ids_per_round":MAX_IDS,"efetch_max_seconds_per_round":MAX_ENRICH_SECONDS,
       "paper_batch_stop_reason":state.get("paper_batch_stop_reason"),
       "stop":state["stop"],"count_phase_remaining":summary["remaining"],
       "validated_gene_links":0,"validated_mechanisms":0,"validated_novelty":0}
    write(out/"paper_summary.json",s);print("PAPER_CORPUS_SUMMARY",json.dumps(s))
    return 2 if a.live and not a.rebuild_only and state["stop"] in {"source_stop","in_flight"} else 0
if __name__=="__main__":raise SystemExit(main())
