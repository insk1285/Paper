"""Build auditable before/after clinical dossiers and apply source-specific updates.

Evidence availability is not a discovery quota. Preserve all trials with direct
literature, and never translate registry status into efficacy or novelty.
"""
import argparse, collections as C, hashlib, json, re
from pathlib import Path
from icd_clinical_pipeline import load, write, GROUPS
from icd_clinical_literature_join import jsonl, emit
from icd_development_evidence_reassessment import stable_hash
from icd_integrated_gap_atlas import keyed

ROOT=Path(__file__).resolve().parents[1]/"research/icd"
POLICY=ROOT/"clinical_origin_comparison_appraisals.json"

def route(r):
    if r["background_pmids"] and r["core_result_candidate_pmids"]:
        return "earlier_background_and_core_result_candidate"
    if r["background_pmids"] and r["post_start_exact_nct_pmids"]:
        return "earlier_background_and_post_start_nct"
    if r["background_pmids"]:return "earlier_background_only"
    if r["post_start_exact_nct_pmids"]:return "post_start_nct_only"
    if r["pre_start_result_label_conflict_pmids"]:return "earlier_result_label_scope_conflict"
    return "additional_source_discovery_required"

def source_pointer(row,record):
    if row["source_xml_sha256"]!=record.get("source_xml_sha256") or not record.get("abstract_sections"):
        raise ValueError("source record mismatch")
    title=row.get("title") or ""
    cautions=[]
    if re.search(r"\bsingle.arm\b",title,re.I):cautions.append("explicit_single_arm_title_not_randomized_comparison")
    if re.search(r"\b(?:updated|follow.up|long.term|extension|post.hoc|subgroup|pooled)\b",title,re.I):
        cautions.append("later_or_secondary_analysis_title_review")
    return {"pmid":row["pmid"],"title":title,"url":row["source_url"],"timing":row["timing"],
        "reference_roles":row["original_reference_roles"],"review_route":row["route"],
        "source_xml_sha256":record["source_xml_sha256"],
        "section_locators":[{"index":i,"label":v.get("label"),"category":v.get("category"),
            "text_sha256":hashlib.sha256(v["text"].encode()).hexdigest()} for i,v in enumerate(record["abstract_sections"])],
        "source_attribution":row["source_attribution"],"title_cautions":cautions,"scientific_claim_validated":False}

def build(reassessment,direct,synthesis,out):
    out.mkdir(parents=True,exist_ok=True)
    rs=load(reassessment/"summary.json");ds=load(direct/"summary.json");ss=load(synthesis/"summary.json")
    if rs["input_sha256"]["direct"]!=hashlib.sha256((direct/"summary.json").read_bytes()).hexdigest():
        raise ValueError("direct source mismatch")
    if ds["mode"]!="abstracts" or not load(direct/"abstract_checkpoint.json")["complete"] or not ss["clinical_complete_census"]:
        raise ValueError("incomplete source")
    trials=keyed(jsonl(reassessment/"trial_development_evidence_queue.jsonl"),"nct_id")
    if len(trials)!=rs["trial_count"]:raise ValueError("trial count")
    records=keyed(jsonl(direct/"abstract_records.jsonl"),"pmid")
    if len(records)!=ds["abstract_xml_records_returned"]:raise ValueError("record count")
    paired={n for n,r in trials.items() if r["background_pmids"] and r["post_start_exact_nct_pmids"]}
    core={n for n,r in trials.items() if route(r)=="earlier_background_and_core_result_candidate"}
    if len(paired)!=rs["trial_flags"]["both_background_and_exact_post_start_abstracts"] or len(core)!=rs["trial_flags"]["both_background_and_core_result_candidates"] or not core<=paired:
        raise ValueError("cohort mismatch")
    links=C.defaultdict(dict);seen=set()
    for x in jsonl(reassessment/"clinical_publication_role_review.jsonl"):
        n,i=x["nct_id"],x["pmid"]
        if n not in trials or (n,i) in seen:raise ValueError("unknown or duplicate trial reference")
        seen.add((n,i))
        if n in paired:links[n][i]=x
    if len(seen)!=rs["trial_paper_links"]:raise ValueError("reference count")
    source_trials={};group={x:g for g,states in GROUPS.items() for x in states};all_count=0
    for x in jsonl(synthesis/"trial_gap_review_queue.jsonl"):
        all_count+=1
        if x["nct_id"] in trials:
            n=x["nct_id"]
            if n in source_trials or group[x["status"]]!=trials[n]["registry_group"]:raise ValueError("trial identity mismatch")
            source_trials[n]=x
    if all_count!=ss["clinical_unique_trials"] or set(source_trials)!=set(trials):
        raise ValueError("clinical source loss")
    policy=load(POLICY);cases=keyed(policy["appraisals"],"nct_id")
    if not set(cases)<=core:raise ValueError("manual appraisal outside reviewed source cohort")
    for n,c in cases.items():
        x=source_trials[n]
        if (x["trial_start"],x["status"],x["lead_sponsor"]["name"])!=(c["trial_start"],c["registry_status"],c["sponsor"]):
            raise ValueError("registry source drift "+n)
        if c["novelty_validated"] or c["research_ready"] or not c["overlap"] or not c["falsifier"]:raise ValueError("unsupported claim")
        pre={s["pmid"] for s in c["sources"] if s["role"].startswith("pre_start")}
        post={s["pmid"] for s in c["sources"] if s["role"].startswith("primary_result")}
        if not pre or not pre<=set(trials[n]["background_pmids"]) or not post or not post<=set(trials[n]["core_result_candidate_pmids"]):
            raise ValueError("missing reviewed pre/post evidence "+n)
    stats=C.Counter();code_scope=set();unique_papers=set();title_caution_links=0
    with (out/"paired_development_dossiers.jsonl").open("w",encoding="utf-8") as f:
        for n in sorted(paired):
            t=trials[n];x=source_trials[n];pre=[];post=[]
            for i in t["background_pmids"]:
                pre.append(source_pointer(links[n][i],records[i]));unique_papers.add(i)
            for i in t["post_start_exact_nct_pmids"]:
                v=source_pointer(links[n][i],records[i]);v["core_result_candidate"]=i in t["core_result_candidate_pmids"]
                title_caution_links+=bool(v["title_cautions"]);post.append(v);unique_papers.add(i)
            code_scope.update(t["candidate_codes"])
            emit(f,{"nct_id":n,"scope":x["conditions"],"phase":x["phase"],"start":x["trial_start"],"status":x["status"],
                "lead_sponsor":x["lead_sponsor"],"candidate_codes":t["candidate_codes"],
                "earlier_sources":pre,"later_sources":post,"source_evidence_sha256":x["evidence_context_sha256"],
                "priority_route":route(t),"curated_appraisal":cases.get(n),
                "remaining_gates":["verify earlier rationale versus background","compare historical treatment and technology",
                    "validate actual endpoint results and contradictory evidence","search overlapping molecular research","formulate falsifiable question"],
                "novelty_validated":False,"research_ready":False})
    with (out/"full_direct_route_discovery_queue.jsonl").open("w",encoding="utf-8") as f:
        for n,t in sorted(trials.items()):
            x=source_trials[n];r=route(t);stats[r]+=1
            emit(f,{"nct_id":n,"registered_conditions":x["conditions"],"status":x["status"],"candidate_codes":t["candidate_codes"],
                "route":r,"has_curated_appraisal":n in cases,"discovery_eligible":True,
                "next_source_requirement":"original protocol or rationale, scope, result, contemporary literature and competing research",
                "novelty_validated":False})
    previous=load(reassessment/"prior_gap_reassessment_queue.json")
    expected={(x["registry"],x["record_index"],i) for x in previous for i in x["additional_linked_abstract_pmids"]}
    actual={(x["registry"],x["record_index"],x["pmid"]) for x in policy["additional_source_reviews"]}
    if actual!=expected or len(actual)!=len(policy["additional_source_reviews"]):raise ValueError("additional evidence scope drift")
    for r in policy["additional_source_reviews"]:
        if records[r["pmid"]]["source_xml_sha256"]!=r["source_xml_sha256"]:raise ValueError("prior review hash mismatch")
        ref=next(x for x in previous if x["registry"]==r["registry"] and x["record_index"]==r["record_index"])
        original=load(ROOT/r["registry"])["appraisals"][r["record_index"]]
        if stable_hash(original)!=ref["appraisal_sha256"]:raise ValueError("original appraisal drift")
    write(out/"prior_appraisal_source_updates.json",policy["additional_source_reviews"])
    write(out/"curated_origin_comparisons.json",policy["appraisals"])
    summary={"direct_route_trial_count":len(trials),"all_census_trial_count":all_count,"paired_dossiers":len(paired),
        "core_candidate_dossiers":len(core),"core_candidate_registry_groups":dict(C.Counter(trials[n]["registry_group"] for n in core)),
        "paired_candidate_icd_codes":len(code_scope),"unique_pmid_source_pointers":len(unique_papers),
        "later_source_title_cautions":title_caution_links,"discovery_route_counts":dict(stats),
        "new_curated_origin_appraisals":len(cases),"previous_appraisal_updates":len({(r["registry"],r["record_index"]) for r in policy["additional_source_reviews"]}),
        "additional_sources_reviewed":len(actual),"registry_status_outcome_counterexamples":sum(c.get("outcome_status")=="positive_primary_result_despite_terminated_registry" for c in cases.values()),
        "validated_novelty":0,"research_ready":0,"new_pubmed_requests":0,
        "input_sha256":{k:hashlib.sha256((p/"summary.json").read_bytes()).hexdigest() for k,p in [("reassessment",reassessment),("direct",direct),("synthesis",synthesis)]}}
    write(out/"summary.json",summary)
    print("ICD_ORIGIN_COMPARISON",json.dumps(summary,sort_keys=True),flush=True)
    return summary

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("reassessment","direct","synthesis","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();build(a.reassessment,a.direct,a.synthesis,a.output)
if __name__=="__main__":main()
