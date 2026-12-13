"""Join registry evidence to the ICD qualitative atlas without claiming novelty.

The registry is an index of trials, not a census of unique development assets.
Disease, mechanism, indication, time and patient scope must be reviewed separately.
"""
import argparse
import collections as C
import hashlib
import json
from pathlib import Path

from icd_clinical_pipeline import GROUPS, MANIFEST, REVIEWS, load, norm, write

def jsonl(path):
    with path.open(encoding="utf-8") as f:
        for line in f:
            if line.strip():
                yield json.loads(line)

def emit(f,row):
    f.write(json.dumps(row, ensure_ascii=False, separators=(",",":"))+"\n")

def digest(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,ensure_ascii=False).encode()).hexdigest()

def unique(rows,key):
    out={}
    for r in rows:
        k=r[key]
        if k in out: raise ValueError("duplicate "+str(k))
        out[k]=r
    return out

def validate_reviews(rows):
    result=unique(rows,"nct_id")
    for r in rows:
        if r["novelty_validated"] is not False or r["causal_attribution_validated"] is not False:
            raise ValueError("unsupported reviewed claim")
        for s in r["sources"]:
            if not s["url"].startswith("https://"):
                raise ValueError("source URL missing")
            if s["temporal_role"] in {"pre_start","pre_start_registration"}:
                if not r["trial_start"] or not s["date"] or s["date"]>r["trial_start"]:
                    raise ValueError("invalid pre-start chronology")
    return result

def assess_trial(r,review):
    codes=sorted({x["code"] for x in r["icd_mapping_candidates"]})
    cues=sorted({x["cue"] for x in r["context_cues"] if x["field"]!="eligibility_exclusion"})
    requirements=["historical_standard_care","prior_development_and_competing_programs",
                  "patient_scope_and_treatment_line","dated_pre_start_rationale","clinical_results_and_remaining_need",
                  "human_molecular_evidence","study_overlap_and_independent_validation","data_and_assay_feasibility"]
    if not codes:
        requirements.insert(0,"condition_and_cohort_mapping")
    if any(x.get("ambiguous") for x in r["icd_mapping_candidates"]):
        requirements.insert(0,"ambiguous_scope_review")
    if r["status"] in GROUPS["stopped"]:
        requirements.append("adjudicate_reported_stop_reason_not_assume_efficacy_failure")
    if "biomarker_selection" in cues:
        requirements.append("positive_eligibility_and_predictive_vs_prognostic")
    if "combination_strategy" in cues or "prior_treatment_inadequate" in cues:
        requirements.append("resistance_and_prior_therapy_strata")
    return {"nct_id":r["nct_id"],"source_url":r["source_url"],"conditions":r["conditions"],"candidate_codes":codes,
        "phase":r["phases"],"status":r["status"],"lead_sponsor":r["lead_sponsor"],
        "reported_industry_roles":r["reported_industry_roles"],
        "trial_start":r["status_dates"].get("startDateStruct",{}).get("date"),
        "results_posted":r.get("results_posted"),"reported_stop_reason":r.get("why_stopped_reported"),
        "context_cues_not_validated":cues,"review_requirements":requirements,
        "origin_review":review,"origin_evidence_status":review["origin_status"] if review else "unreviewed",
        "hypotheses":r["gap_questions"] if not review else [{"question":q,"status":"hypothesis_only"} for q in review["residual_gap_questions"]],
        "evidence_context_sha256":digest([r["nct_id"],r["status_dates"],r["conditions"],r["icd_mapping_candidates"],r["interventions"],r["eligibility_criteria"],r.get("why_stopped_reported"),review]),
        "clinical_success_validated":False,"novelty_validated":False,"research_ready":False}

def build(clinical,lit,output,allow_partial=False):
    manifest=load(MANIFEST)["rows"]
    m=unique(manifest,"code")
    review_index=validate_reviews(load(REVIEWS)["reviews"])
    q=lit/"qualitative"
    base=load(lit/"summary.json"); qs=load(q/"summary.json")
    if base["source_run"]!=qs["source_run"]:
        raise ValueError("literature source mismatch")
    knowledge=unique(load(q/"category_knowledge_assessments.json"),"code")
    if set(knowledge)!=set(m):
        raise ValueError("literature/ICD category mismatch")
    if any(knowledge[c]["label"]!=r["label"] for c,r in m.items()):
        raise ValueError("literature/ICD labels mismatch")
    candidates=load(q/"candidate_evidence_assessments.json")
    if len({(x["code"],x["research_type"]) for x in candidates})!=len(candidates):
        raise ValueError("duplicate research question")
    output.mkdir(parents=True,exist_ok=True)
    seen=set(); linked=C.defaultdict(set); per_code=C.defaultdict(C.Counter)
    labels=C.defaultdict(set); assets=C.defaultdict(set)
    sources={}; state_counts=C.Counter(); origin_counts=C.Counter(); stopped_counts=C.Counter()
    review_tasks=C.Counter(); industry_count=0; direct_reviewed=set(); multi_code=0
    versions=set(); curated=[]
    with (output/"trial_gap_review_queue.jsonl").open("w",encoding="utf-8") as f, (output/"trial_icd_links.jsonl").open("w",encoding="utf-8") as links:
        for group in GROUPS:
            folder=clinical/group
            if not (folder/"summary.json").exists():
                if allow_partial: continue
                raise ValueError("missing clinical shard "+group)
            s=load(folder/"summary.json")
            if s["group"]!=group or s.get("icd_categories")!=len(m):
                raise ValueError("shard identity mismatch")
            if not allow_partial and (not s["complete_census"] or s["unique_trials"]!=s["registry_reported_total"]):
                raise ValueError("incomplete clinical shard "+group)
            versions.add(json.dumps(s["version_start"],sort_keys=True))
            versions.add(json.dumps(s["version_end"],sort_keys=True))
            sources[group]={k:s[k] for k in ("complete_census","unique_trials","registry_reported_total","version_start","version_end")}
            n=0
            for r in jsonl(folder/"trials.jsonl"):
                n+=1; ident=r["nct_id"]
                if ident in seen or r["status"] not in GROUPS[group]:
                    raise ValueError("duplicate trial or wrong shard")
                seen.add(ident); state_counts[r["status"]]+=1
                industry_count+=bool(r["reported_industry_roles"])
                review=review_index.get(ident)
                row=assess_trial(r,review)
                origin_counts[row["origin_evidence_status"]]+=1
                if review: direct_reviewed.add(ident)
                for x in row["review_requirements"]: review_tasks[x]+=1
                if group=="stopped":
                    stopped_counts["reason_reported" if r.get("why_stopped_reported") else "reason_missing"]+=1
                if not row["candidate_codes"]:
                    for condition in r["conditions"]:
                        if condition.strip(): labels[condition].add(ident)
                multi_code+=len(row["candidate_codes"])>1
                for code in row["candidate_codes"]:
                    if code not in m or m[code]["non_disease_or_special"]:
                        raise ValueError("unexpected disease code")
                    linked[code].add(ident); per_code[code][group]+=1
                    emit(links,{"code":code,"nct_id":ident,"status_group":group,
                        "mappings":[x for x in r["icd_mapping_candidates"] if x["code"]==code],
                        "scope_validated":False})
                for x in r["therapeutic_intervention_leads"]:
                    if x.get("experimental_arm_link") and x.get("name"):
                        assets[(norm(x["name"]),x["name"])].add(ident)
                emit(f,row)
            if n!=s["unique_trials"]: raise ValueError("trial count mismatch")
            if group=="active" and (folder/"curated_trial_readback.json").exists():
                for r in load(folder/"curated_trial_readback.json"):
                    if r["nct_id"] not in review_index: raise ValueError("unexpected curated study")
                    curated.append(assess_trial(r,review_index[r["nct_id"]]))
    if len(versions)>1 and not allow_partial:
        raise ValueError("registry data timestamp drift across shards")
    complete=set(sources)==set(GROUPS) and all(s["complete_census"] for s in sources.values()) and len(versions)==1
    rows=[]
    for c,r in sorted(m.items()):
        k=knowledge[c]
        rows.append({"code":c,"label":r["label"],"special":r["non_disease_or_special"],
            "literature_context_sha256":k["context_sha256"],"literature_domains":k["domain_assessments"],
            "clinical_candidate_trials":len(linked[c]),"clinical_candidate_status_counts":dict(per_code[c]),
            "clinical_coverage_status":"special_scope" if r["non_disease_or_special"] else
            ("candidate_scope_review_required" if linked[c] else "not_mapped_no_absence_inference"),
            "research_ready":False,"novelty_validated":False})
    cand=[{**r,"clinical_candidate_trials":len(linked[r["code"]]),
        "clinical_status_counts":dict(per_code[r["code"]]),
        "clinical_link_status":"same_code_context_only_not_question_level_evidence",
        "additional_gates":["indication_subtype_and_asset_match","historical_development_rationale",
        "prior_and_ongoing_clinical_question_overlap","clinical_outcome_and_residual_gap_review"]} for r in candidates]
    write(output/"category_clinical_literature_map.json",rows)
    write(output/"candidate_clinical_gap_context.json",cand)
    write(output/"curated_origin_dossiers.json",curated)
    # Review entire queues; counts aid ordering, not scientific merit.
    with (output/"unmapped_condition_review_queue.jsonl").open("w",encoding="utf-8") as f:
        for label,ids in sorted(labels.items(),key=lambda x:(-len(x[1]),x[0])):
            emit(f,{"condition":label,"trial_count":len(ids),"nct_ids":sorted(ids),"mapping_status":"requires_review"})
    with (output/"experimental_asset_resolution_queue.jsonl").open("w",encoding="utf-8") as f:
        for (n,label),ids in sorted(assets.items(),key=lambda x:(-len(x[1]),x[0])):
            emit(f,{"raw_name":label,"normalized_name":n,"trial_count":len(ids),"nct_ids":sorted(ids),
                "next_action":"resolve exact molecule, synonyms, target and action; distinguish combination, formulation and ownership",
                "asset_identity_validated":False})
    summary={"clinical_shards":sources,"clinical_complete_census":complete,"clinical_unique_trials":len(seen),
        "industry_involved_trials":industry_count,"clinical_status_counts":dict(state_counts),
        "clinical_origin_review_counts":dict(origin_counts),"curated_readback_dossiers":len(curated),
        "curated_reviewed_trials_in_census":len(direct_reviewed),"stopped_reason_counts":dict(stopped_counts),
        "trial_review_requirement_counts":dict(review_tasks),"multi_code_candidate_trials":multi_code,
        "icd_categories":len(rows),"mapped_candidate_categories":sum(bool(x["clinical_candidate_trials"]) for x in rows),
        "unmapped_condition_labels":len(labels),"experimental_asset_raw_names":len(assets),
        "literature_source_run":base["source_run"],"literature_papers":base["unique_pmids"],
        "literature_research_candidates":len(cand),"candidates_with_same_code_clinical_context":sum(bool(x["clinical_candidate_trials"]) for x in cand),
        "validated_novelty":0,"research_ready":0,"validated_absence":0}
    write(output/"summary.json",summary)
    print("ICD_CLINICAL_LITERATURE_JOIN",json.dumps(summary,sort_keys=True),flush=True)
    return summary

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--clinical",required=True,type=Path)
    p.add_argument("--literature",required=True,type=Path)
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("--allow-partial",action="store_true")
    a=p.parse_args()
    build(a.clinical,a.literature,a.output,a.allow_partial)

if __name__=="__main__":
    main()
