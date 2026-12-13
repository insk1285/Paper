"""Whole-ICD evidence routing: research gap discovery precedes feasibility.
Registry state, reported outcomes, regulatory decisions and scientific conclusions are distinct.
"""
import argparse,collections as C,hashlib,itertools,json
from pathlib import Path
from icd_clinical_pipeline import MANIFEST, GROUPS, load, write
from icd_clinical_literature_join import jsonl, emit
from icd_clinical_evidence_adjudication import exact_date

ROOT=Path(__file__).resolve().parents[1]/"research/icd"
def keyed(rows,key):
    out={}
    for r in rows:
        if r[key] in out:raise ValueError("duplicate "+str(r[key]))
        out[r[key]]=r
    return out
def routes(special,knowledge,counts):
    if special:return ["special_scope_clinical_or_epidemiological_review"]
    r=["pathogenesis_and_unresolved_molecular_question","subtype_endotype_assessment",
       "historical_standard_care_and_research_environment","academic_to_clinical_translation_review",
       "novel_question_discovery_independent_of_data_access"]
    if counts.get("active"):r.append("ongoing_development_rationale")
    if counts.get("completed"):r.append("completed_trial_outcome_and_regulatory_review")
    if counts.get("stopped"):r.append("negative_or_stopped_program_rationale_review")
    if counts.get("unknown"):r.append("uncertain_registry_status_review")
    if not sum(counts.values()):r.append("unresolved_trial_mapping_not_evidence_of_absence")
    if any(v.get("source_review_candidate_pmids") for v in knowledge.values()):
        r.append("appraise_academic_sources_and_counterevidence")
    else:r.append("retrieve_missing_academic_evidence")
    return r
def case_check(case,row):
    if case["start"]!=row["trial_start"] or case["registry_status"]!=row["status"] or case["sponsor"]!=row["lead_sponsor"]["name"]:
        raise ValueError("case source drift: "+case["nct_id"])
    if case["novelty_validated"] or case["research_ready"]:raise ValueError("unsupported claim")
    if not case["residual_question"] or not case["falsifier"] or not case["new_experiment_option"]:raise ValueError("incomplete hypothesis")
    for s in case["sources"]:
        if not s["url"].startswith("https://") or not s["finding"]:raise ValueError("untraceable source")
        if s["role"].startswith("pre_start") and (not exact_date(s["date"]) or not exact_date(case["start"]) or exact_date(s["date"])>=exact_date(case["start"])):
            raise ValueError("source chronology")
def build(digest,synthesis,landscape,out):
    m=keyed(load(MANIFEST)["rows"],"code")
    k=keyed(load(digest/"qualitative/category_knowledge_assessments.json"),"code")
    l=keyed(load(landscape/"icd_landscape.json"),"code")
    ds=load(digest/"summary.json");qs=load(digest/"qualitative/summary.json")
    ss=load(synthesis/"summary.json");ls=load(landscape/"summary.json")
    if set(m)!=set(k) or set(m)!=set(l):raise ValueError("scope drift")
    if any(m[c]["label"]!=k[c]["label"] or m[c]["label"]!=l[c]["label"] for c in m):raise ValueError("label mismatch")
    if ds["source_run"]!=qs["source_run"]:raise ValueError("literature provenance mismatch")
    if not ss["clinical_complete_census"] or ss["clinical_unique_trials"]!=ls["trials"] or str(ss["clinical_actions_run_id"])!=str(ls["source_synthesis"]):
        raise ValueError("clinical provenance mismatch")
    out.mkdir(parents=True,exist_ok=True)
    tasks=load(ROOT/"research_work_registry_v2.json")
    if len(keyed(tasks["tasks"],"id"))!=24:raise ValueError("work registry scope mismatch")
    cases=keyed(load(ROOT/"clinical_balanced_origin_appraisals.json")["cases"],"nct_id")
    prior=load(ROOT/"clinical_gap_feasibility_appraisals.json")["appraisals"]
    schemes=load(ROOT/"molecular_subtype_reference.json")
    studies=load(ROOT/"cross_disease_subtype_studies.json")
    subtype=C.defaultdict(list);transfer=C.defaultdict(list);case_by_code=C.defaultdict(list)
    for r in schemes:
        for c in r["codes"]:
            if c not in m:raise ValueError("unknown subtype code")
            subtype[c].append(r["id"])
    for r in studies:
        for c in r["provisional_codes"]:
            if c not in m:raise ValueError("unknown transfer code")
            transfer[c].append(r["id"])
    for r in cases.values():
        for c in r["codes"]:
            if c not in m or m[c]["non_disease_or_special"]:raise ValueError("invalid curated scope")
            case_by_code[c].append({"nct_id":r["nct_id"],"route":r["route"],"scope":r["scope"]})
    for r in prior:
        c=r.get("icd_candidate")
        if c in m:
            case_by_code[c].append({"nct_id":r["nct_id"],"route":"prior_negative_program_appraisal","scope":r["phenotype"],"scope_candidate_only":True})
    counts=C.defaultdict(C.Counter);seen=set();readbacks=set();case_rows=[]
    group_map={s:g for g,states in GROUPS.items() for s in states}
    with (out/"clinical_context_routes.jsonl").open("w",encoding="utf-8") as f:
        for x,y in itertools.zip_longest(jsonl(synthesis/"trial_gap_review_queue.jsonl"),jsonl(landscape/"trial_landscape.jsonl")):
            if x is None or y is None or x["nct_id"]!=y["nct_id"] or x["status"]!=y["status"] or x["evidence_context_sha256"]!=y["trial_context_sha256"]:
                raise ValueError("trial context mismatch")
            n=x["nct_id"]
            if n in seen:raise ValueError("duplicate trial")
            seen.add(n);g=group_map[x["status"]]
            c=cases.get(n)
            if c:
                case_check(c,x);readbacks.add(n)
                case_rows.append({"nct_id":n,"snapshot_status":x["status"],"snapshot_codes":y["candidate_codes"],"curated_codes":c["codes"],"case":c})
            for code in y["candidate_codes"]:
                if code not in m or m[code]["non_disease_or_special"]:raise ValueError("unexpected code")
                counts[code][g]+=1
                counts[code]["results_posted"]+=bool(x["results_posted"])
                counts[code]["origin_review_present"]+=x["origin_evidence_status"]!="unreviewed"
            emit(f,{"nct_id":n,"status_group":g,"codes":y["candidate_codes"],"results_posted":x["results_posted"],
                "curated_source_route":c["route"] if c else None,
                "candidate_target_ids":y["source_target_ids"],"scope_validated":False,
                "efficacy_validated_by_status":False})
    if len(seen)!=ss["clinical_unique_trials"] or readbacks!=set(cases):raise ValueError("missing clinical rows")
    write(out/"balanced_origin_appraisals.json",case_rows)
    all_targets=C.defaultdict(set);active_targets=C.defaultdict(set);coverage=C.Counter();review_counts=C.Counter()
    rows=[]
    for c,r in sorted(m.items()):
        special=r["non_disease_or_special"]; domains=k[c]["domain_assessments"]; cl=l[c]; cl_counts=cl["trial_counts"]
        if any(counts[c][g]!=cl_counts.get(g,0) for g in GROUPS):raise ValueError("category trial count drift "+c)
        rs=routes(special,domains,cl_counts)
        if not special:
            coverage["disease_categories"]+=1
            coverage["diseases_with_clinical_mapping_candidates"]+=bool(sum(cl_counts.values()))
            coverage["diseases_without_clinical_mapping_candidates"]+=not bool(sum(cl_counts.values()))
            coverage["diseases_with_active_trial_context"]+=bool(cl_counts.get("active"))
            coverage["diseases_with_completed_trial_context"]+=bool(cl_counts.get("completed"))
            coverage["diseases_with_stopped_trial_context"]+=bool(cl_counts.get("stopped"))
            coverage["diseases_with_academic_review_pmids"]+=any(v.get("source_review_candidate_pmids") for v in domains.values())
            coverage["diseases_with_subtype_reference"]+=bool(subtype[c])
            coverage["diseases_with_curated_clinical_case_context"]+=bool(case_by_code[c])
            coverage["diseases_with_clinical_target_candidates"]+=bool(cl["candidate_target_ids"])
            for t in cl["candidate_target_ids"]:all_targets[t].add(c)
            for t in cl["active_candidate_target_ids"]:active_targets[t].add(c)
        else:coverage["special_categories"]+=1
        review_counts.update(rs)
        rows.append({"code":c,"label":r["label"],"special":special,"literature_context_sha256":k[c]["context_sha256"],
            "literature_domains":domains,"subtype_reference_ids":subtype[c],"cross_disease_source_study_ids":transfer[c],
            "clinical_trial_counts":cl_counts,"results_posted_trial_context":counts[c]["results_posted"],
            "origin_review_context":counts[c]["origin_review_present"],"industry_name_candidates":cl["industry_names"],
            "active_industry_name_candidates":cl["active_industry_names"],"target_candidates":cl["candidate_target_ids"],
            "active_target_candidates":cl["active_candidate_target_ids"],"curated_case_context":case_by_code[c],
            "review_routes":rs,"gap_discovery_status":"evidence_review_required",
            "novelty_validated":False,"feasibility_separate_gate":True})
    write(out/"integrated_disease_knowledge_atlas.json",rows)
    target_rows=[]
    for t,cs in sorted(all_targets.items()):
        if len(cs)>1:
            target_rows.append({"target_id":t,"disease_code_candidates":sorted(cs),"active_disease_code_candidates":sorted(active_targets[t]),
                "next_gates":["verify disease and cell scope","compare action direction and modality","check causal evidence and safety",
                    "search prior cross-disease studies and contradictory evidence"],"transfer_validated":False})
    write(out/"shared_target_transfer_review.json",target_rows)
    write(out/"work_registry.json",tasks)
    summary={"atlas_categories":len(rows),**dict(coverage),"literature_source_run":ds["source_run"],"literature_unique_pmids":ds["unique_pmids"],
        "clinical_source_run":ss["clinical_actions_run_id"],"clinical_trials":len(seen),"review_routes":dict(review_counts),
        "shared_target_cross_disease_candidates":len(target_rows),"shared_targets_with_multiple_active_codes":sum(len(r["active_disease_code_candidates"])>1 for r in target_rows),
        "curated_new_cases":len(case_rows),"curated_new_case_routes":dict(C.Counter(r["case"]["route"] for r in case_rows)),
        "curated_unmapped_case_ids":[r["nct_id"] for r in case_rows if not r["curated_codes"]],
        "prior_negative_appraisals":len(prior),"work_task_status":dict(C.Counter(t["status"] for t in tasks["tasks"])),
        "legacy_candidate_count":ds["candidate_digests"],"new_questions_not_validated":len(case_rows),
        "validated_novelty":0,"research_ready":0,
        "source_summary_sha256":{name:hashlib.sha256((p/"summary.json").read_bytes()).hexdigest() for name,p in [("digest",digest),("synthesis",synthesis),("landscape",landscape)]}}
    write(out/"summary.json",summary)
    print("ICD_INTEGRATED_GAP_ATLAS",json.dumps(summary,sort_keys=True),flush=True)
    return summary
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("digest","synthesis","landscape","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();build(a.digest,a.synthesis,a.landscape,a.output)
if __name__=="__main__":main()
