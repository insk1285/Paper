"""Review missing clinical mappings and expand source-scoped subtype references.

Exact condition strings and paper-title holds are review routes. They neither
establish an ICD crosswalk nor evidence of absent or successful development.
"""
import argparse, collections as C, json, re
from pathlib import Path
from icd_clinical_pipeline import MANIFEST, GROUPS, load, write
from icd_clinical_literature_join import jsonl, emit
from icd_integrated_gap_atlas import keyed
from icd_molecular_subtype import references

ROOT=Path(__file__).resolve().parents[1]/"research/icd"
POLICY=ROOT/"endotype_academic_gap_review.json"
def key(s):
    return " ".join(re.findall(r"[a-z0-9]+",s.casefold()))
def alias_index(rules):
    out=C.defaultdict(set)
    for r in rules:
        for a in r["aliases"]:
            k=key(a)
            if not k:raise ValueError("empty alias")
            out[k].add(r["code"])
    return out
def audit_papers(row,rule,papers):
    holds=set(rule["hold_pmids"]);ids=set(row["academic_source_candidate_pmids"])
    if holds-ids:raise ValueError("review hold PMID not in source queue "+row["code"])
    if ids-set(papers):raise ValueError("missing source PMID")
    return [{"pmid":i,"title":papers[i].get("title"),"source_url":papers[i]["source"],
             "review_status":"title_scope_hold" if i in holds else "source_scope_not_yet_validated",
             "scope_validated":False} for i in sorted(ids,key=int)]
def build(digest,transfer,landscape,out):
    m=keyed(load(MANIFEST)["rows"],"code")
    d=load(digest/"summary.json");t=load(transfer/"summary.json");l=load(landscape/"summary.json")
    if t["current_source_run"]!=d["source_run"] or t["current_pmids"]!=d["unique_pmids"] or t["clinical_trials"]!=l["trials"]:
        raise ValueError("source mismatch")
    q=keyed(load(transfer/"academic_to_clinical_review_queue.json"),"code")
    p=load(POLICY);rules=keyed(p["rules"],"code")
    if set(q)!=set(rules):raise ValueError("review cohort drift; update reviewed rules")
    if any(c not in m or m[c]["non_disease_or_special"] for c in rules):raise ValueError("invalid review code")
    r=references();ids=keyed(r,"id")
    if not set(p["added_scheme_ids"])<=set(ids):raise ValueError("new reference not installed")
    for x in r:
        if not set(x["codes"])<=set(m) or any(m[c]["non_disease_or_special"] for c in x["codes"]):
            raise ValueError("reference code mismatch")
    papers=keyed(jsonl(digest/"paper_digests.jsonl"),"pmid")
    if len(papers)!=d["unique_pmids"]:raise ValueError("paper count drift")
    out.mkdir(parents=True,exist_ok=True)
    idx=alias_index(rules.values());counts=C.defaultdict(C.Counter); matched=C.defaultdict(set)
    orgs=C.defaultdict(set);ncts=set();case_rows={};seen=set()
    state={s:g for g,states in GROUPS.items() for s in states}
    with (out/"condition_alias_trial_review.jsonl").open("w",encoding="utf-8") as f:
        for x in jsonl(landscape/"trial_landscape.jsonl"):
            n=x["nct_id"]
            if n in seen:raise ValueError("duplicate trial")
            seen.add(n)
            if n=="NCT07891286":case_rows[n]=x
            hits=C.defaultdict(set)
            for label in x["conditions"]:
                for c in idx.get(key(label),set()):hits[c].add(label)
            if not hits:continue
            ncts.add(n)
            for c,labels in hits.items():
                matched[c].add(n);counts[c][state[x["status"]]]+=1
                for a in x["reported_industry_roles"]:
                    if a.get("name"):orgs[c].add(a["name"])
                emit(f,{"code":c,"nct_id":n,"registered_status":x["status"],"condition_strings":sorted(labels),
                        "all_conditions":x["conditions"],"old_candidate_codes":x["candidate_codes"],
                        "industry_roles":x["reported_industry_roles"],"candidate_drug_ids":x["experimental_arm_drug_name_candidates"],
                        "scope_note":rules[c]["note"],"mapping_validated":False})
    if len(seen)!=l["trials"]:raise ValueError("trial loss")
    case=case_rows.get("NCT07891286")
    if not case or "NCT07891286" not in matched["D22"] or case["status"]!="NOT_YET_RECRUITING":
        raise ValueError("curated case missing or status drift")
    rows=[];holds=0;unique_holds=set();paper_links=0
    for c in sorted(q):
        a=audit_papers(q[c],rules[c],papers)
        hold=[x["pmid"] for x in a if x["review_status"]=="title_scope_hold"]
        holds+=len(hold);unique_holds.update(hold);paper_links+=len(a)
        rows.append({"code":c,"label":q[c]["label"],"review_route":rules[c]["route"],"scope_note":rules[c]["note"],
                     "paper_scope_review":a,"trial_alias_candidates":len(matched[c]),"trial_status_counts":dict(counts[c]),
                     "reported_industry_name_candidates":sorted(orgs[c]),
                     "clinical_scope_status":"alias_matches_require_review" if matched[c] else "not_resolved_in_existing_census",
                     "novelty_validated":False})
    write(out/"academic_gap_scope_audit.json",rows)
    new_codes={c for i in p["added_scheme_ids"] for c in ids[i]["codes"]}
    all_codes={c for x in r for c in x["codes"]}
    prior_codes={c for x in r if x["id"] not in p["added_scheme_ids"] for c in x["codes"]}
    for a in p["appraisals"]:
        if a["novelty_validated"] or a["research_ready"] or not a["sources"] or not a["overlap"]:raise ValueError("unsupported case")
    write(out/"endotype_gap_appraisals.json",p["appraisals"])
    write(out/"subtype_reference_coverage.json",[{"code":c,"label":v["label"],"special":v["non_disease_or_special"],
               "reference_ids":[x["id"] for x in r if c in x["codes"]]} for c,v in m.items()])
    summary={"disease_scope_review_rows":len(rows),"paper_code_links_reviewed_for_routing":paper_links,
      "title_scope_hold_links":holds,"title_scope_hold_unique_pmids":len(unique_holds),
      "all_linked_trial_candidates":len(ncts),"trial_code_candidate_links":sum(map(len,matched.values())),
      "categories_with_alias_trial_candidates":sum(bool(matched[c]) for c in q),
      "categories_remaining_unresolved":sum(not matched[c] for c in q),
      "categories_with_active_alias_candidates":sum(bool(counts[c]["active"]) for c in q),
      "review_route_counts":dict(C.Counter(x["review_route"] for x in rows)),
      "prior_reference_schemes":len(r)-len(p["added_scheme_ids"]),"reference_schemes":len(r),
      "prior_disease_codes_with_reference":len(prior_codes),"disease_codes_with_reference":len(all_codes),
      "added_reference_codes":sorted(new_codes-prior_codes),"source_appraisals":len(p["appraisals"]),
      "clinical_snapshot_trials":len(seen),"digest_source_run":d["source_run"],
      "validated_new_icd_mappings":0,"validated_novelty":0,"research_ready":0}
    write(out/"summary.json",summary);print("ICD_ENDOTYPE_ACADEMIC",json.dumps(summary,sort_keys=True),flush=True)
    return summary
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("digest","transfer","landscape","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();build(a.digest,a.transfer,a.landscape,a.output)
if __name__=="__main__":main()
