"""Incremental source review and condition-specific target transfer leads.
No target action, disease scope, clinical success, or novelty is inferred from co-listing."""
import argparse, collections as C, hashlib, json
from pathlib import Path
from icd_clinical_pipeline import MANIFEST, GROUPS, load, write
from icd_clinical_literature_join import jsonl, emit
from icd_integrated_gap_atlas import keyed
ROOT=Path(__file__).resolve().parents[1]/"research/icd"

def sha(row):
    return hashlib.sha256(json.dumps(row,sort_keys=True,ensure_ascii=False,separators=(",",":")).encode()).hexdigest()

def paper_delta(previous,current,out):
    def read(folder):
        p=keyed(jsonl(folder/"paper_digests.jsonl"),"pmid")
        q=keyed(jsonl(folder/"qualitative/paper_assessments.jsonl"),"pmid")
        s=load(folder/"summary.json")
        if set(p)!=set(q) or len(p)!=s["unique_pmids"]:raise ValueError("paper inventory mismatch")
        for i in p:
            if p[i]["source_evidence_sha256"]!=q[i]["source_evidence_sha256"]:raise ValueError("paper appraisal provenance")
        return p,q,s
    old,oq,os=read(previous);new,nq,ns=read(current)
    summary=C.Counter();affected=set()
    with (out/"incremental_paper_review_queue.jsonl").open("w",encoding="utf-8") as f:
        for i,r in new.items():
            if i not in old:route="new_pmid"
            elif sha(r)!=sha(old[i]):route="paper_digest_or_scope_changed"
            elif sha(nq[i])!=sha(oq[i]):route="qualitative_appraisal_changed"
            else:route="unchanged_reuse"
            summary[route]+=1
            if route!="unchanged_reuse":
                affected.update(r["codes"])
                affected.update(old.get(i,{}).get("codes",[]))
                emit(f,{"pmid":i,"route":route,"codes":r["codes"],"status":r["status"],"source_evidence_sha256":r["source_evidence_sha256"],
                    "previous_evidence_sha256":old.get(i,{}).get("source_evidence_sha256"),"current_appraisal":nq[i],"source_url":r["source"]})
        for i in sorted(set(old)-set(new)):
            summary["missing_from_current_snapshot"]+=1;affected.update(old[i]["codes"])
            emit(f,{"pmid":i,"route":"missing_from_current_snapshot","previous_codes":old[i]["codes"],"review_required":True})
    return {"previous_source_run":os["source_run"],"current_source_run":ns["source_run"],"previous_pmids":len(old),"current_pmids":len(new),
        "paper_delta":dict(summary),"affected_category_candidates":len(affected)}

def mechanism_rows(drug):
    for m in drug["mechanisms"]:
        # Complex/multi-protein target mechanisms are not allocated to individual genes.
        if m.get("targetType")!="single protein" or len(set(m.get("targets") or []))!=1:continue
        a=m.get("actionType")
        if not a or a in {"OTHER","UNKNOWN","BINDING AGENT","MODULATOR"}:continue
        yield m["targets"][0],a,m

def scoped_pairs(trial):
    # Require a unique ICD code for the exact ontology condition and membership in trial candidates.
    # Multi-code conditions are retained in the original landscape, not forced here.
    for pair in trial["direct_source_indication_pair_candidates"]:
        d,e=pair["drug_id"],pair["disease_id"]
        codes={c["code"] for x in trial["new_ontology_context"] if e in x["disease_ids"] for c in x["code_candidates"] if c["disease_id"]==e}
        if len(codes)==1 and codes<=set(trial["candidate_codes"]):
            yield d,e,next(iter(codes))

def build(previous,current,atlas,landscape,adj,out):
    out.mkdir(parents=True,exist_ok=True)
    a=load(atlas/"summary.json");l=load(landscape/"summary.json");j=load(adj/"summary.json")
    cur=load(current/"summary.json")
    if a["literature_source_run"]!=cur["source_run"] or a["literature_unique_pmids"]!=cur["unique_pmids"] or a["clinical_trials"]!=l["trials"] or j["trials"]!=l["trials"] or str(a["clinical_source_run"])!=str(l["source_synthesis"]):
        raise ValueError("snapshot mismatch")
    delta=paper_delta(previous,current,out)
    drugs=keyed(load(landscape/"drug_mechanism_registry.json"),"id")
    target=keyed(load(landscape/"target_pathway_registry.json"),"id")
    broad=keyed(load(atlas/"shared_target_transfer_review.json"),"target_id")
    manifest=keyed(load(MANIFEST)["rows"],"code")
    # Pair-specific confirmation is linked to the NCT, never copied from another trial.
    pairs={}
    for r in jsonl(adj/"asset_indication_competition_history.jsonl"):
        k=(r["drug_id"],r["disease_id"])
        if k in pairs:raise ValueError("duplicate pair")
        pairs[k]=keyed(r["registered_trial_context"],"nct_id")
    if len(pairs)!=j["asset_indication_pairs"]:raise ValueError("pair count mismatch")
    contexts=C.defaultdict(lambda:C.defaultdict(lambda:{"trials":set(),"strong":set(),"drugs":set(),"ontologies":set(),"groups":C.defaultdict(set)}))
    seen=set();linked=set();strong=set();scope_pair_count=0
    group={s:g for g,states in GROUPS.items() for s in states}
    for trial in jsonl(landscape/"trial_landscape.jsonl"):
        n=trial["nct_id"];g=group[trial["status"]]
        if n in seen:raise ValueError("duplicate trial")
        seen.add(n)
        for d,e,c in set(scoped_pairs(trial)):
            if c not in manifest or manifest[c]["non_disease_or_special"]:raise ValueError("scope mismatch")
            if n not in pairs.get((d,e),{}):raise ValueError("missing NCT pair provenance")
            r=pairs[d,e][n]
            if r["status_group"]!=g:raise ValueError("status mismatch")
            scope_pair_count+=1
            for t,action,m in mechanism_rows(drugs[d]):
                if t not in broad:continue
                v=contexts[t,action][c];v["trials"].add(n);v["groups"][g].add(n);v["drugs"].add(d);v["ontologies"].add(e);linked.add(n)
                if r["singleton_nct_report_context"]:
                    v["strong"].add(n);strong.add(n)
    if len(seen)!=l["trials"]:raise ValueError("trial loss")
    count=C.Counter();kept=set()
    with (out/"same_target_action_transfer_queue.jsonl").open("w",encoding="utf-8") as f:
        for (t,action),by_code in sorted(contexts.items()):
            if len(by_code)<2:continue
            kept.add(t);count["same_action_target_groups"]+=1
            both=[c for c,v in by_code.items() if v["strong"]]
            active=[c for c,v in by_code.items() if v["groups"].get("active")]
            count["groups_with_two_singleton_supported_codes"]+=len(both)>=2
            count["groups_with_multiple_active_codes"]+=len(active)>=2
            count["groups_with_completed_and_active_context"]+=any(v["groups"].get("completed") for v in by_code.values()) and bool(active)
            count["groups_with_stopped_and_active_context"]+=any(v["groups"].get("stopped") for v in by_code.values()) and bool(active)
            rows=[{"code":c,"label":manifest[c]["label"],"nct_ids":sorted(v["trials"]),"singleton_report_nct_ids":sorted(v["strong"]),
                "drug_ids":sorted(v["drugs"]),"ontology_ids":sorted(v["ontologies"]),
                "status_counts":{g:len(ids) for g,ids in v["groups"].items()}} for c,v in sorted(by_code.items())]
            emit(f,{"target_id":t,"target_annotation":target.get(t),"action_type":action,"condition_scope_context":rows,
                "source_url":"https://platform.opentargets.org/target/"+t,
                "source_action_not_trial_mechanism":True,"transfer_validated":False,"novelty_validated":False})
    # Retain broad targets excluded from the narrow route, for separate scope review.
    write(out/"broader_target_review.json",[{"target_id":t,"reason":"no_two_condition_scoped_single_protein_same_action_context","review_required":True} for t in sorted(set(broad)-kept)])
    cases=load(ROOT/"cross_disease_gap_appraisals.json")
    for r in cases["appraisals"]:
        if r["novelty_validated"] or r["research_ready"] or not r["sources"] or not r["falsifier"]:raise ValueError("unsupported case")
    write(out/"cross_disease_gap_appraisals.json",cases)
    # Missing clinical links are evidence-acquisition routes, not evidence of no development.
    ac=[]
    for r in load(atlas/"integrated_disease_knowledge_atlas.json"):
        if r["special"]:continue
        pmids=sorted({i for v in r["literature_domains"].values() for i in v.get("source_review_candidate_pmids",[])},key=int)
        if pmids and not r["clinical_trial_counts"]:
            ac.append({"code":r["code"],"label":r["label"],"academic_source_candidate_pmids":pmids,
                "clinical_mapping_status":"unresolved_not_no_program","next_action":"appraise disease mechanism then search registry and corporate pipeline evidence independently","novelty_validated":False})
    write(out/"academic_to_clinical_review_queue.json",ac)
    summary={**delta,"atlas_categories":a["atlas_categories"],"clinical_trials":len(seen),"broad_shared_targets":len(broad),
        "same_action_shared_targets":len(kept),"broader_target_review_count":len(broad)-len(kept),**dict(count),
        "condition_scoped_trial_asset_pairs":scope_pair_count,"trials_in_broad_target_scoped_context":len(linked),
        "trials_with_singleton_report_in_broad_target_context":len(strong),"academic_evidence_without_mapped_trial_categories":len(ac),
        "new_curated_appraisals":len(cases["appraisals"]),"validated_transfer":0,"validated_novelty":0,"research_ready":0}
    write(out/"summary.json",summary);print("ICD_TRANSFER_INCREMENTAL",json.dumps(summary,sort_keys=True),flush=True);return summary
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("previous","current","atlas","landscape","adj","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();build(a.previous,a.current,a.atlas,a.landscape,a.adj,a.output)
if __name__=="__main__":main()
