"""Resolve trial publication chronology and route original clinical sources.
Dates, NCT mentions and registry roles do not establish development causality,
primary outcome identity, or scientific novelty.
"""
import argparse, calendar, collections as C, datetime as dt, hashlib, json, re
import xml.etree.ElementTree as ET
from pathlib import Path
from icd_clinical_pipeline import GROUPS, load, write
from icd_clinical_literature_join import jsonl, emit
from icd_clinical_chronology import interval, pmid, requests
from icd_integrated_gap_atlas import keyed

MONTH={m.lower():i for i,m in enumerate(calendar.month_abbr) if m}
def trial_interval(s):
    if not isinstance(s,str):return None
    m=re.fullmatch(r"(\d{4})(?:-(\d{2})(?:-(\d{2}))?)?",s)
    if not m:return None
    try:
        y=int(m[1])
        if not m[2]:return dt.date(y,1,1),dt.date(y,12,31)
        month=int(m[2])
        if m[3]:
            d=dt.date(y,month,int(m[3]));return d,d
        return dt.date(y,month,1),dt.date(y,month,calendar.monthrange(y,month)[1])
    except (ValueError,IndexError):return None

def publication_interval(s):
    a=interval(s)
    if a:return a
    m=re.fullmatch(r"(\d{4}) ([A-Za-z]{3})[-–]([A-Za-z]{3})",(s or "").strip())
    if not m:return None
    y=int(m[1]);lo=MONTH.get(m[2].lower());hi=MONTH.get(m[3].lower())
    if not lo or not hi or hi<lo:return None
    try:return dt.date(y,lo,1),dt.date(y,hi,calendar.monthrange(y,hi)[1])
    except ValueError:return None

def timing(meta,start):
    t=trial_interval(start)
    dates=[v for k in ("pubdate","epubdate") if (v:=publication_interval(meta.get(k)))]
    if not t or not dates:return "unresolved_date_bounds"
    lo=min(v[0] for v in dates);hi=min(v[1] for v in dates)
    if hi<t[0]:return "pre_start_nonoverlap"
    if lo>t[1]:return "post_start_nonoverlap"
    return "overlap_or_same_day"

def parse_abstracts(raw,ids):
    root=ET.fromstring(raw); wanted=set(ids);out={}
    if root.tag!="PubmedArticleSet":raise ValueError("unexpected EFetch root")
    for a in root.findall("PubmedArticle"):
        i=a.findtext("MedlineCitation/PMID")
        if i not in wanted or i in out:raise ValueError("unexpected or duplicate PMID")
        sections=[{"label":v.get("Label"),"category":v.get("NlmCategory"),"text":"".join(v.itertext())}
                  for v in a.findall("MedlineCitation/Article/Abstract/AbstractText")]
        acc=sorted({v.text.upper() for v in a.findall(".//DataBank/AccessionNumberList/AccessionNumber")
                    if v.text and re.fullmatch(r"NCT\d{8}",v.text,re.I)})
        out[i]={"pmid":i,"abstract_sections":sections,"registered_nct_ids":acc,
                "source_xml_sha256":hashlib.sha256(ET.tostring(a,encoding="utf-8")).hexdigest()}
    return out

def source_route(n,meta,roles,t,abstract):
    types={x.casefold() for x in meta.get("publication_types",[])}
    if types&{"retracted publication","retraction of publication","published erratum","expression of concern"}:
        return "correction_or_retraction_context_review"
    title=meta.get("title") or ""
    content=" ".join([title]+[x["text"] for x in abstract.get("abstract_sections",[])])
    mentioned=set(re.findall(r"\bNCT\d{8}\b",content,re.I))
    mentioned={x.upper() for x in mentioned}|set(abstract.get("registered_nct_ids",[]))
    if t=="unresolved_date_bounds" or t=="overlap_or_same_day":return "date_and_scope_review"
    if t=="pre_start_nonoverlap":
        return "pre_start_result_label_conflict_review" if "RESULT" in roles else "pre_start_rationale_or_context_review"
    if n in mentioned:
        return "post_start_exact_nct_primary_or_secondary_source_review"
    if mentioned:
        return "post_start_other_nct_mentioned_review"
    if "RESULT" in roles:return "post_start_registry_result_scope_review"
    return "post_start_context_review"

def read_inputs(chrono,adj,digest):
    s=load(chrono/"summary.json")
    if s["route"]!="direct_result" or not s["all_batches_attempted"]:raise ValueError("incomplete chronology")
    meta=keyed(jsonl(chrono/"pubmed_records.jsonl"),"pmid")
    wanted=set(load(chrono/"direct_result_ids.json"))
    if len(wanted)!=s["requested"] or len(meta)!=s["metadata_returned"] or not set(meta)<=wanted:raise ValueError("PMID inventory mismatch")
    original={}
    for x in jsonl(chrono/"trial_literature_chronology.jsonl"):
        k=(x["nct_id"],x["pmid"],x["registry_reference_role"])
        if k in original or x["pmid"] not in wanted:raise ValueError("invalid chronology link")
        original[k]=x
    if len(original)!=s["trial_reference_role_links"]:raise ValueError("reference link count mismatch")
    ds=load(digest/"summary.json");papers=keyed(jsonl(digest/"paper_digests.jsonl"),"pmid")
    if len(papers)!=ds["unique_pmids"]:raise ValueError("digest mismatch")
    trials={};links=C.defaultdict(lambda:C.defaultdict(set));seen=set()
    for x in jsonl(adj/"trial_origin_source_review_queue.jsonl"):
        n=x["nct_id"]
        if n in seen:raise ValueError("duplicate NCT")
        seen.add(n)
        for ref in x["linked_literature"]:
            i=pmid(ref["id"])
            if i not in wanted:continue
            k=(n,i,ref["type"])
            if k not in original or x["trial_start"]!=original[k]["trial_start"]:raise ValueError("chronology source mismatch")
            links[n][i].add(ref["type"])
        if n in links:trials[n]=x
    if len(seen)!=load(adj/"summary.json")["trials"] or sum(len(v) for z in links.values() for v in z.values())!=len(original):
        raise ValueError("clinical link loss")
    return s,meta,wanted,original,ds,papers,trials,links

def collect(meta,wanted,out):
    # Fetch the XML once, reusing existing ESummary metadata. Every selected ID is attempted.
    ids=sorted(wanted,key=int);all_rows={};n=150
    with (out/"abstract_records.jsonl").open("w",encoding="utf-8") as f:
        for offset in range(0,len(ids),n):
            batch=ids[offset:offset+n]
            rows=parse_abstracts(requests("efetch",batch),batch)
            for i,r in rows.items():
                if i in all_rows:raise ValueError("duplicate acquired abstract record")
                all_rows[i]=r;emit(f,r)
            f.flush()
            write(out/"abstract_checkpoint.json",{"expected":len(ids),"attempted":min(offset+n,len(ids)),"returned":len(all_rows),"complete":False})
            print("DIRECT_CLINICAL_ABSTRACT_BATCH",offset,len(all_rows),len(ids),flush=True)
    write(out/"abstract_checkpoint.json",{"expected":len(ids),"attempted":len(ids),"returned":len(all_rows),"complete":True})
    return all_rows

def build(chrono,adj,digest,out,mode="inventory"):
    out.mkdir(parents=True,exist_ok=True)
    s,meta,wanted,original,ds,papers,trials,links=read_inputs(chrono,adj,digest)
    abstracts=collect(meta,wanted,out) if mode=="abstracts" else {}
    counts=C.Counter();role_counts=C.Counter();old_unresolved=C.Counter();routes=C.Counter();group_routes=C.defaultdict(C.Counter)
    by_trial=C.defaultdict(C.Counter);group_map={x:g for g,states in GROUPS.items() for x in states}
    with (out/"direct_clinical_source_review.jsonl").open("w",encoding="utf-8") as f:
        for n,refs in links.items():
            x=trials[n];g=group_map[x["status"]]
            for i,roles in refs.items():
                m=meta.get(i,{});p=papers.get(i,{});a=abstracts.get(i,{})
                t=timing(m,x["trial_start"]);r=source_route(n,m,roles,t,a)
                counts[t]+=1;routes[r]+=1;group_routes[g][r]+=1;by_trial[n][r]+=1
                for role in roles:
                    role_counts[(role,t)]+=1
                    if original[n,i,role]["recorded_publication_timing"]=="date_or_start_unresolved":old_unresolved[t]+=1
                emit(f,{"nct_id":n,"pmid":i,"trial_group":g,"trial_start":x["trial_start"],
                    "registered_roles":sorted(roles),"publication_timing":t,"source_review_route":r,
                    "publication_types":m.get("publication_types",[]),"source_url":m.get("source_url"),
                    "title":m.get("title"),"abstract_retrieval_status":"abstract_present" if a.get("abstract_sections") else "record_without_abstract" if a else "not_retrieved_or_not_returned",
                    "existing_digest_scope":p.get("scope_status_by_code",{}),"existing_digest_evidence_sha256":p.get("source_evidence_sha256"),
                    "trial_specific_rationale_validated":False,"primary_outcome_validated":False,"novelty_validated":False})
    with (out/"trial_development_review_queue.jsonl").open("w",encoding="utf-8") as f:
        for n,route_counts in sorted(by_trial.items()):
            x=trials[n]
            emit(f,{"nct_id":n,"status":x["status"],"candidate_codes":x["candidate_codes"],"trial_start":x["trial_start"],
                    "industry_roles":x["reported_industry_roles"],"route_counts":dict(route_counts),
                    "remaining_evidence":["verify original protocol and dated rationale","appraise primary and secondary results against population and endpoint",
                    "compare prior and competing studies, molecular scope and residual question"],"novelty_validated":False})
    summary={"mode":mode,"requested_pmids":len(wanted),"metadata_pmids":len(meta),"trials":len(trials),
        "unique_nct_pmid_links":sum(counts.values()),"reference_role_links":sum(role_counts.values()),
        "publication_timing_counts":dict(counts),"role_timing_counts":[{"role":r,"timing":t,"count":v} for (r,t),v in sorted(role_counts.items())],
        "previously_unresolved_role_links_reclassified":dict(old_unresolved),"review_routes":dict(routes),
        "review_routes_by_registry_group":{g:dict(v) for g,v in group_routes.items()},
        "trials_with_pre_start_and_post_start_candidates":sum(any(k.startswith("pre_start") for k in z) and any(k.startswith("post_start") for k in z) for z in by_trial.values()),
        "existing_digest_overlap_pmids":len(wanted&set(papers)),
        "existing_digest_abstract_overlap_pmids":sum(bool(papers[i].get("abstract_available")) for i in wanted&set(papers)),
        "pmc_identifier_candidates":sum(any(x.get("idtype")=="pmc" for x in r.get("articleids",[])) for r in meta.values()),
        "abstract_xml_records_returned":len(abstracts),"abstracts_present":sum(bool(x["abstract_sections"]) for x in abstracts.values()),
        "digest_source_run":ds["source_run"],"source_chronology_summary_sha256":hashlib.sha256((chrono/"summary.json").read_bytes()).hexdigest(),
        "validated_primary_outcomes":0,"validated_development_rationale":0,"validated_novelty":0}
    write(out/"summary.json",summary)
    print("ICD_DIRECT_CLINICAL_REVIEW",json.dumps(summary,sort_keys=True),flush=True)
    return summary

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("chrono","adj","digest","output"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--mode",choices=("inventory","abstracts"),default="inventory")
    a=p.parse_args();build(a.chrono,a.adj,a.digest,a.output,a.mode)
if __name__=="__main__":main()
