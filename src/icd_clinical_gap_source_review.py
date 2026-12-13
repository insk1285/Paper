"""Route all scientific-stop trials to source-specific review using acquired literature.
This is source triage, not automatic adjudication of mechanism failure or novelty.
"""
import argparse, collections as C, hashlib, re
from pathlib import Path
from icd_clinical_pipeline import load, write
from icd_clinical_literature_join import jsonl, emit
from icd_clinical_chronology import scientific, pmid, chronology

ROOT=Path(__file__).resolve().parents[1]
APPRAISALS=ROOT/"research/icd/clinical_gap_feasibility_appraisals.json"
def text(r):
    return " ".join([r.get("title") or ""]+[x.get("text") or "" for x in r.get("abstract_sections",[])])
def source_route(nct,meta,timing,roles):
    if not meta:return "metadata_missing"
    if timing=="recorded_publication_pre_start":return "pre_start_context_scope_review"
    if timing!="recorded_publication_after_start":return "publication_or_trial_start_date_review"
    accession=nct in meta.get("registered_nct_ids",[])
    mentions=bool(re.search(r"\b"+re.escape(nct)+r"\b",text(meta),re.I))
    if accession or mentions:
        return "post_start_exact_nct_source_review"
    if "RESULT" in roles:return "post_start_registry_result_reference_scope_review"
    return "post_start_indirect_context_review"
def fulltext_route(meta):
    if any(x.get("idtype")=="pmc" and re.fullmatch(r"PMC\d+",x.get("value","")) for x in meta.get("articleids",[])):
        return "pmc_candidate_access_and_license_check"
    if meta.get("abstract_sections"):return "abstract_only_fulltext_discovery"
    return "fulltext_or_abstract_required"
def build(adj,chrono,out):
    source=load(adj/"summary.json"); ch=load(chrono/"summary.json")
    if ch["route"]!="scientific_stop" or not ch["all_batches_attempted"]:raise ValueError("incomplete chronology input")
    selected={r["nct_id"]:r for r in jsonl(adj/"stop_reason_review_queue.jsonl") if scientific(r["reason"])}
    if len(selected)!=ch["scientific_stop_trials"]:raise ValueError("scientific cohort mismatch")
    papers={}
    for p in jsonl(chrono/"pubmed_records.jsonl"):
        if p["pmid"] in papers:raise ValueError("duplicate PMID")
        papers[p["pmid"]]=p
    if len(papers)!=ch["metadata_returned"]:raise ValueError("metadata count mismatch")
    out.mkdir(parents=True,exist_ok=True)
    review=load(APPRAISALS)
    by_nct={x["nct_id"]:x for x in review["appraisals"]}
    if len(by_nct)!=len(review["appraisals"]):raise ValueError("duplicate appraisal")
    seen=set();linked=set();routed=C.Counter();flags=C.Counter();paper_routes=C.defaultdict(set);covered=0
    with (out/"scientific_trial_source_review.jsonl").open("w",encoding="utf-8") as tf, (out/"scientific_trial_paper_review.jsonl").open("w",encoding="utf-8") as pf:
        for r in jsonl(adj/"trial_origin_source_review_queue.jsonl"):
            n=r["nct_id"]
            if n not in selected:continue
            if n in seen:raise ValueError("duplicate trial")
            seen.add(n);refs=C.defaultdict(set);non_numeric=[]
            for x in r["linked_literature"]:
                i=pmid(x["id"])
                if i:refs[i].add(x["type"])
                else:non_numeric.append(x)
            routes=C.Counter()
            for i,roles in sorted(refs.items()):
                p=papers.get(i,{})
                timing=chronology(p,r["trial_start"])
                route=source_route(n,p,timing,roles)
                routes[route]+=1;routed[route]+=1
                linked.add(i);paper_routes[i].add(route)
                emit(pf,{"nct_id":n,"pmid":i,"roles":sorted(roles),"publication_timing":timing,"source_review_route":route,
                    "fulltext_route":fulltext_route(p),"title":p.get("title"),"source_url":"https://pubmed.ncbi.nlm.nih.gov/"+i+"/",
                    "source_scope_validated":False,"outcome_validated":False})
            covered+=bool(refs)
            flags["no_numeric_linked_reference"]+=not bool(refs)
            flags["pre_start_reference_candidate"]+=bool(routes["pre_start_context_scope_review"])
            flags["post_start_exact_nct_reference_candidate"]+=bool(routes["post_start_exact_nct_source_review"])
            flags["both_pre_start_and_post_start_exact_nct"]+=bool(routes["pre_start_context_scope_review"] and routes["post_start_exact_nct_source_review"])
            flags["non_numeric_reference_present"]+=bool(non_numeric)
            s=selected[n];curated=by_nct.get(n)
            if curated and (curated["trial_start"]!=r["trial_start"] or curated["registry_status"]!=r["status"]):raise ValueError("curated source drift "+n)
            emit(tf,{"nct_id":n,"status":r["status"],"trial_start":r["trial_start"],"candidate_codes":r["candidate_codes"],
                "reported_industry_roles":r["reported_industry_roles"],"reported_reason":s["reason"],"results_posted":s["results_posted"],
                "numeric_reference_count":len(refs),"source_review_route_counts":dict(routes),"non_numeric_references":non_numeric,
                "pair_context":r["pair_context"],"curated_appraisal_id":n if curated else None,
                "required_next_evidence":["resolve_original_protocol_and_pre_start_rationale","review_results_and_alternative_explanations",
                    "review_competing_studies_and_subtype_overlap","check_data_endpoint_match_and_independent_validation"],
                "novelty_validated":False,"research_ready":False})
    if seen!=set(selected) or set(by_nct)-seen:raise ValueError("cohort or curated trial loss")
    if linked-set(papers) and not ch["metadata_missing"]:raise ValueError("unexpected missing PMID")
    with (out/"paper_fulltext_review_queue.jsonl").open("w",encoding="utf-8") as f:
        for i,p in sorted(papers.items()):
            emit(f,{"pmid":i,"title":p.get("title"),"routes":sorted(paper_routes[i]),"fulltext_route":fulltext_route(p),
                "articleids":p.get("articleids",[]),"manual_evidence_review_completed":False})
    summary={"scientific_stop_trials":len(seen),"trials_with_numeric_references":covered,
        "unique_pmid_candidates_linked_to_selected_trials":len(linked),"paper_trial_links":sum(routed.values()),
        "source_review_routes":dict(routed),"trial_flags_nonexclusive":dict(flags),
        "paper_fulltext_routes":dict(C.Counter(fulltext_route(p) for p in papers.values())),
        "curated_feasibility_appraisals":len(by_nct),"curated_decisions":dict(C.Counter(x["decision"] for x in by_nct.values())),
        "input_sha256":{"chronology_summary":hashlib.sha256((chrono/"summary.json").read_bytes()).hexdigest(),
        "adjudication_summary":hashlib.sha256((adj/"summary.json").read_bytes()).hexdigest()},
        "validated_novelty":0,"research_ready":0}
    write(out/"summary.json",summary);write(out/"clinical_gap_feasibility_appraisals.json",review)
    print("ICD_CLINICAL_GAP_SOURCE_REVIEW",summary,flush=True)
    return summary
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("adjudication","chronology","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();build(a.adjudication,a.chronology,a.output)
if __name__=="__main__":main()
