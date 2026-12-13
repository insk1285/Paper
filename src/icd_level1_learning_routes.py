"""Generate breadth-first ICD learning routes without claiming automatic adequacy."""
import argparse, collections as C, hashlib, json, re
from pathlib import Path

CRITERIA=("pathogenesis","molecular_subtype","academic_knowledge","clinical_origin","clinical_outcomes_competition","cross_disease","research_gap","preliminary_novelty")
ROOT=Path(__file__).resolve().parents[1]/"research/icd"
def load(p):return json.loads(p.read_text(encoding="utf-8"))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def canonical_sha(p):return hashlib.sha256(json.dumps(load(p),sort_keys=True,separators=(",",":"),ensure_ascii=False).encode("utf-8")).hexdigest()
def write(p,v):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(v,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
def indexed(rows,key):
    result={r[key]:r for r in rows}
    if len(result)!=len(rows):raise ValueError("duplicate "+key)
    return result

def candidate(v,reason):
    return {"state":"source_candidate_only" if v else "source_missing_or_unmapped","reason":reason}
def route(knowledge,atlas,reference_ids,prior,new,legacy):
    dom=knowledge["domain_assessments"]
    acad={i for d in dom.values() for i in d.get("source_review_candidate_pmids",[])}
    def pmids(*ds):return {i for k in ds for i in dom[k].get("source_review_candidate_pmids",[])}
    trials=sum(atlas["clinical_trial_counts"].values())
    axes={
      "pathogenesis":candidate(pmids("pathogenesis","molecular_network"),"Appraise actual causal and molecular evidence."),
      "molecular_subtype":candidate(reference_ids or pmids("molecular_subtype"),"Distinguish source-specific subtypes from patient assignment; no forced taxonomy."),
      "academic_knowledge":candidate(acad,"Review scope, findings, design and contradictory evidence."),
      "clinical_origin":candidate(trials,"Dated background and historical care; linked trials alone do not establish origin."),
      "clinical_outcomes_competition":candidate(trials,"Validate phenotype, endpoints, sponsor and competing programs; no-result mapping is not evidence of absence."),
      "cross_disease":candidate(atlas.get("cross_disease_source_study_ids") or atlas.get("target_candidates") or pmids("cross_disease_relationship"),"Test biological comparability rather than co-listed target."),
      "research_gap":candidate(prior or legacy or pmids("unresolved_questions","research_opportunity"),"Prior questions or cues are not validated novelty."),
      "preliminary_novelty":candidate(prior or legacy,"Check current publications, protocols and counterevidence. No fixed question count.")}
    if new:
        # Keep current scoped review distinct from entire parent code.
        for k in CRITERIA:
            axes[k]={"state":new["criteria"][k]["state"],"reason":new["criteria"][k]["finding"],"scope":new["scope"]}
        status=new["disposition"]
    elif prior:
        status="reuse_prior_dossier_record_exit"
        for k in CRITERIA:
            axes[k]={"state":"prior_review_requires_exit_record","reason":"Reuse existing scoped dossier, record explicit sufficiency or outstanding gate."}
    else:
        status="source_appraisal_ready" if acad else "retrieve_and_scope_academic_sources"
    return {"code":knowledge["code"],"label":knowledge["label"],"academic_review_candidate_pmids":len(acad),
      "clinical_candidate_trials":trials,"subtype_reference_ids":sorted(reference_ids),
      "prior_dossier_ids":prior,"legacy_question_review_count":legacy,
      "current_scoped_review_id":new["id"] if new and new.get("review_provenance")!="inherited_prior_dossier" else None,
      "inherited_exit_record_id":new["id"] if new and new.get("review_provenance")=="inherited_prior_dossier" else None,
      "review_provenance":new.get("review_provenance","scoped_level1_review") if new else None,
      "criteria":axes,"next_route":status,"parent_disease_learning_complete":False,"validated_novelty":False}

def build(digest,atlas,out):
    df=digest/"qualitative/category_knowledge_assessments.json"
    af=atlas/"integrated_disease_knowledge_atlas.json"
    k=indexed(load(df),"code");a=indexed(load(af),"code")
    if set(k)!=set(a):raise ValueError("scope mismatch")
    # Preserve every scoped review across batches. Fail closed on duplicate code
    # until an explicit supersession record is added, rather than silently overwriting.
    files=sorted(ROOT.glob("level1_learning_batch*.json"),key=lambda f:int(re.search(r"batch(\d+)\.json$",f.name).group(1)))
    if not files:raise ValueError("no learning batches")
    fresh={};batches=[]
    for f in files:
        b=load(f)
        rows=indexed(b["dossiers"],"code_candidate")
        source_ids={s["id"] for s in b["sources"]}
        if len(source_ids)!=len(b["sources"]):raise ValueError("duplicate source")
        trial_ids={r["nct_id"] for r in b["registry_readbacks"]}
        if len(trial_ids)!=len(b["registry_readbacks"]):raise ValueError("duplicate trial readback")
        if set(rows)&set(fresh):raise ValueError("duplicate reviewed parent code requires explicit supersession")
        for r in rows.values():
            if set(r["criteria"])!=set(CRITERIA) or not set(r["source_ids"])<=source_ids or not set(r["registry_ids"])<=trial_ids:
                raise ValueError("invalid reviewed dossier")
            if r["validated_novelty"] or r["research_ready"] or r["parent_disease_learning_complete"]:raise ValueError("unsupported approval")
            if not all(v["finding"].strip() for v in r["criteria"].values()):raise ValueError("missing exit reason")
            if (r["disposition"]=="level2_conditional")!=bool(r["question"]):raise ValueError("inconsistent conditional question")
        fresh.update(rows)
        batches.append({"file":f.name,"sha256":sha(f),"scoped_codes":len(rows),
          "source_records":len(source_ids),"registry_records":len(trial_ids),
          "dispositions":dict(C.Counter(r["disposition"] for r in rows.values())),
          "conditional_questions":sum(r["disposition"]=="level2_conditional" for r in rows.values())})
    inherited={}
    exit_file=ROOT/"level1_prior_dossier_exit_records.json"
    if exit_file.exists():
        inherited=indexed(load(exit_file)["records"],"code_candidate")
        for r in inherited.values():
            source_path=ROOT.parents[1]/r["prior_dossier_path"]
            if not source_path.is_file() or canonical_sha(source_path)!=r["prior_dossier_json_sha256"]:raise ValueError("stale inherited dossier")
            prior_batch=load(source_path)
            originals=[x for x in prior_batch["dossiers"] if x["id"]==r["inherited_dossier_id"] and x["code_candidate"]==r["code_candidate"]]
            if len(originals)!=1 or originals[0]["scope"]!=r["scope"] or set(r["source_ids"])!=set(originals[0]["source_ids"]):raise ValueError("inherited scope mismatch")
            qs={q["id"]:q for q in prior_batch["questions"]}
            cond=r["inherited_conditional_question_ids"];holds=r["inherited_hold_question_ids"]
            if any(i not in qs or qs[i]["code_candidates"]!=[r["code_candidate"]] or not qs[i]["decision"].startswith("conditional_") for i in cond):raise ValueError("inherited conditional mismatch")
            if any(i not in qs or r["code_candidate"] not in qs[i]["code_candidates"] or not qs[i]["decision"].startswith("hold_") for i in holds):raise ValueError("inherited hold mismatch")
            if (r["disposition"]=="level2_conditional")!=bool(cond) or r["question"] is not None:raise ValueError("inherited decision mismatch")
            if set(r["criteria"])!=set(CRITERIA) or not all(v["finding"].strip() for v in r["criteria"].values()):raise ValueError("invalid inherited criteria")
            if r.get("review_provenance")!="inherited_prior_dossier" or any(r[x] for x in ("validated_novelty","research_ready","parent_disease_learning_complete")):raise ValueError("unsupported inherited approval")
        if set(inherited)&set(fresh):raise ValueError("fresh/inherited code collision")
    new={**inherited,**fresh}
    ref=C.defaultdict(list)
    for r in load(ROOT/"molecular_subtype_reference.json"):
        for code in r["codes"]:ref[code].append(r["id"])
    prior=C.defaultdict(list)
    for f in sorted(ROOT.glob("mechanism_driven_discovery_batch*.json")):
        for r in load(f)["dossiers"]:prior[r["code_candidate"]].append(r["id"])
    legacy=C.Counter()
    for f in sorted(ROOT.glob("question_level_evidence_review*.json")):
        for r in load(f)["decisions"]:legacy[r["code"]]+=1
    disease=[c for c in sorted(k) if not a[c]["special"]]
    if len(disease)!=1298 or len(k)!=2090 or set(new)-set(disease):raise ValueError("scope count")
    out.mkdir(parents=True,exist_ok=True)
    routes=[route(k[c],a[c],ref[c],prior[c],new.get(c),legacy[c]) for c in disease]
    with (out/"disease_learning_routes.jsonl").open("w",encoding="utf-8") as f:
        for row in routes:f.write(json.dumps(row,ensure_ascii=False,separators=(",",":"))+"\n")
    criteria_counts={c:dict(C.Counter(r["criteria"][c]["state"] for r in routes)) for c in CRITERIA}
    result={"disease_categories":len(routes),"special_categories_excluded_from_mechanism_denominator":len(k)-len(routes),
      "criteria_routes":len(routes)*len(CRITERIA),"criteria_state_counts":criteria_counts,
      "route_counts":dict(C.Counter(r["next_route"] for r in routes)),
      "academic_candidate_codes":sum(r["academic_review_candidate_pmids"]>0 for r in routes),
      "clinical_candidate_codes":sum(r["clinical_candidate_trials"]>0 for r in routes),
      "subtype_reference_codes":sum(bool(r["subtype_reference_ids"]) for r in routes),
      "prior_mechanism_dossier_codes":sum(bool(r["prior_dossier_ids"]) for r in routes),
      "legacy_review_codes":sum(r["legacy_question_review_count"]>0 for r in routes),
      "scoped_new_level1_review_codes":batches[-1]["scoped_codes"],"scoped_new_dispositions":batches[-1]["dispositions"],
      "cumulative_fresh_scoped_review_codes":len(fresh),"inherited_exit_record_codes":len(inherited),
      "cumulative_scoped_exit_record_codes":len(new),
      "level2_new_conditional_questions":batches[-1]["conditional_questions"],
      "cumulative_level1_conditional_questions":sum(b["conditional_questions"] for b in batches),
      "inherited_conditional_questions_routed":sum(len(r["inherited_conditional_question_ids"]) for r in inherited.values()),
      "source_records_reviewed_in_batch":batches[-1]["source_records"],"registry_records_verified":batches[-1]["registry_records"],
      "level1_batches":batches,
      "parent_disease_learning_complete":0,"validated_novelty":0,"research_ready":0,
      "source_digest_summary_sha256":sha(digest/"summary.json"),"source_clinical_atlas_summary_sha256":sha(atlas/"summary.json"),
      "source_category_knowledge_sha256":sha(df),"source_atlas_sha256":sha(af),
      "digest_source_run":load(digest/"summary.json")["source_run"],"clinical_atlas_literature_source_run":load(atlas/"summary.json")["literature_source_run"],
      "notes":"Different snapshot ages intentionally preserved. All routes are qualitative work queues, not science completion. Special categories remain in original Atlas."}
    write(out/"summary.json",result)
    print(json.dumps(result,sort_keys=True),flush=True)
    return result

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for f in ("digest","atlas","output"):p.add_argument("--"+f,type=Path,required=True)
    args=p.parse_args();build(args.digest,args.atlas,args.output)
