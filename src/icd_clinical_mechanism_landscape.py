"""Resolve clinical asset and disease leads against a pinned Open Targets release.
All trial–drug–disease intersections remain review context, not causal evidence."""
import argparse, collections as C, hashlib, json, re, time, urllib.request
from pathlib import Path
from icd_clinical_pipeline import MANIFEST, CROSSWALK, GROUPS, load, write
from icd_clinical_literature_join import jsonl, emit

RELEASE="26.09"
BASE=f"https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/{RELEASE}/output/"
SETS={"drug_molecule":["id","name","drugType","parentId","synonyms","tradeNames","maximumClinicalStage"],
      "drug_mechanism_of_action":["mechanismOfAction","actionType","chemblIds","references","targetName","targetType","targets"],
      "target":["id","approvedSymbol","approvedName","pathways"],
      "disease":["id","name","dbXRefs","exactSynonyms"],
      "clinical_indication":["id","maxClinicalStage","diseaseId","drugId"]}
STOP={
 "recruitment_or_enrollment":r"\b(recruit\w*|enrol\w*|accrual)\b",
 "efficacy_or_futility":r"\b(futility|lack of efficacy|insufficient efficacy|inefficacy|efficacy endpoint.{0,40}not met)\b",
 "safety_or_toxicity":r"\b(safety|toxicit\w*|adverse event\w*|dose.limiting)\b",
 "funding_or_business":r"\b(fund\w*|business decision|commercial|strategic|financial|portfolio|sponsor decision)\b",
 "supply_or_manufacturing":r"\b(manufactur\w*|drug supply|product supply|supply issue\w*)\b",
 "operational_or_protocol":r"\b(operational|logistic\w*|protocol amendment|site closure|administrative|covid.19)\b",
 "regulatory":r"\b(regulatory|clinical hold|FDA hold|IRB)\b",
}
HEALTHY={"healthy","healthy volunteers","healthy volunteer","healthy subjects","healthy subject","healthy adults","healthy participants","normal healthy volunteers"}
NONASSET={"placebo","matching placebo","vehicle","saline","normal saline","sham","no intervention","standard of care","standard care"}
def key(s):return " ".join((s or "").casefold().split())
def fetch(url):
    for i in range(4):
        try:
            return urllib.request.urlopen(url,timeout=90)
        except OSError:
            if i==3:raise
            time.sleep(2**i)
def prepare(root):
    import pyarrow.parquet as pq
    result=[]
    for name,cols in SETS.items():
        url=BASE+name+"/"
        with fetch(url) as f: html=f.read().decode()
        names=sorted(set(re.findall(r'href="([A-Za-z0-9_.-]+\.parquet)"',html)))
        if not names:raise ValueError("missing dataset "+name)
        folder=root/name;folder.mkdir(parents=True,exist_ok=True)
        for n in names:
            p=folder/n
            if not p.exists():
                temp=p.with_suffix(".tmp")
                with fetch(url+n) as src,temp.open("wb") as dst:
                    for block in iter(lambda:src.read(1024*1024),b""):dst.write(block)
                temp.replace(p)
            f=pq.ParquetFile(p)
            if not set(cols)<=set(f.schema_arrow.names):raise ValueError("schema drift "+name)
            result.append({"dataset":name,"url":url+n,"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"rows":f.metadata.num_rows,"bytes":p.stat().st_size})
    return result
def parquet(root,name):
    import pyarrow.parquet as pq
    for p in sorted((root/name).glob("*.parquet")):
        for batch in pq.ParquetFile(p).iter_batches(columns=SETS[name],batch_size=4096):
            yield from batch.to_pylist()
def drug_index(rows):
    idx=C.defaultdict(set); drugs={}
    for r in rows:
        ident=r["id"]
        if ident in drugs:raise ValueError("duplicate molecule")
        drugs[ident]=r
        for v,kind,source in [(r["name"],"preferred_name","Open Targets")]+[(x["label"],k,x["source"]) for k in ("synonyms","tradeNames") for x in (r.get(k) or [])]:
            if key(v):idx[key(v)].add((ident,kind,source))
    return idx,drugs
def resolve(name,idx,drugs):
    k=key(name)
    if k in NONASSET:return {"status":"nonasset_or_control","matches":[]}
    hits=sorted(idx.get(k,set()))
    ids=sorted({x[0] for x in hits})
    return {"status":"unique_exact_name_candidate" if len(ids)==1 else "ambiguous_name" if ids else "unresolved_name",
            "matches":[{"drug_id":x[0],"name_basis":x[1],"name_source":x[2]} for x in hits],
            "unique_drug_id":ids[0] if len(ids)==1 else None}
def disease_index(rows,manifest,crosswalk):
    allowed={r["code"] for r in manifest if not r["non_disease_or_special"]}
    byref=C.defaultdict(set)
    for r in crosswalk:
        if r["code"] not in allowed or r["status"] not in {"concordant_candidate","ontology_candidate","lexical_only_candidate"}:continue
        for x in r["mondo_ids"]:byref[x.replace(":","_")].add(r["code"])
        for x in set(r["lexical_mesh_ids"])|set(r["ontology_mesh_ids"]):byref["MESH:"+x].add(r["code"])
    idx=C.defaultdict(set); terms={}
    for r in rows:
        ident=r["id"]
        if not ident.startswith(("MONDO_","EFO_","Orphanet_","DOID_")):continue
        refs=r.get("dbXRefs") or []
        cands=set()
        for c in byref.get(ident,set()):cands.add((c,"existing_mondo_crosswalk",ident))
        for ref in refs:
            for c in byref.get(ref,set()):cands.add((c,"existing_mesh_crosswalk",ref))
            match=re.fullmatch(r"(ICD10WHO|ICD10CM|ICD10|ICD-10):([A-Z]\d{2})(?:\.([A-Z0-9]+))?",ref)
            if match and match.group(2) in allowed:
                kind="who_xref_candidate" if match.group(1)=="ICD10WHO" else "non_who_or_unspecified_xref_candidate"
                if match.group(3):kind+="_child_to_parent_context"
                cands.add((match.group(2),kind,ref))
        terms[ident]={"disease_id":ident,"name":r["name"],"code_candidates":[{"code":c,"basis":b,"source_ref":s} for c,b,s in sorted(cands)]}
        for name in [r["name"]]+(r.get("exactSynonyms") or []):
            if len(key(name))>=4 and key(name) not in HEALTHY:idx[key(name)].add(ident)
    return idx,terms
def disease_resolve(label,idx,terms):
    if key(label) in HEALTHY:return {"condition":label,"status":"healthy_label","disease_ids":[],"code_candidates":[]}
    ids=sorted(idx.get(key(label),set()))
    # Different ontologies may use the same term. Do not choose one by order.
    codes={c["code"] for i in ids for c in terms[i]["code_candidates"]}
    return {"condition":label,"status":"ambiguous_ontology_label" if len(ids)>1 else "exact_ontology_label_candidate" if ids else "unresolved_label",
        "disease_ids":ids,"code_candidates":[{**c,"disease_id":i} for i in ids for c in terms[i]["code_candidates"]],
        "unique_code_candidate":next(iter(codes)) if len(codes)==1 else None}
def stop_cues(reason):
    if not reason:return ["reason_missing"]
    result=[k for k,p in STOP.items() if re.search(p,reason,re.I)]
    return result or ["other_or_unclear"]
def build(synthesis,root,out,provenance):
    source=load(synthesis/"summary.json")
    if not source["clinical_complete_census"]:raise ValueError("requires complete synthesis")
    m=load(MANIFEST)["rows"];cw=load(CROSSWALK)["rows"]
    if {x["code"]:x["label"] for x in m}!={x["code"]:x["label"] for x in cw}:raise ValueError("manifest mismatch")
    out.mkdir(parents=True,exist_ok=True)
    di,drugs=drug_index(parquet(root,"drug_molecule"))
    oi,terms=disease_index(parquet(root,"disease"),m,cw)
    targets={r["id"]:r for r in parquet(root,"target")}
    mo=C.defaultdict(list)
    for r in parquet(root,"drug_mechanism_of_action"):
        for d in set(r["chemblIds"] or []):
            mo[d].append({k:r[k] for k in ("mechanismOfAction","actionType","targetName","targetType","references","targets")})
    indications={(r["drugId"],r["diseaseId"]):r["maxClinicalStage"] for r in parquet(root,"clinical_indication")}
    asset_count=C.Counter(); trial_drugs=C.defaultdict(set); drug_trials=C.defaultdict(set)
    with (out/"asset_resolution.jsonl").open("w",encoding="utf-8") as f:
        for r in jsonl(synthesis/"experimental_asset_resolution_queue.jsonl"):
            a=resolve(r["raw_name"],di,drugs);asset_count[a["status"]]+=1
            d=a.get("unique_drug_id")
            if d:
                for n in r["nct_ids"]:trial_drugs[n].add(d);drug_trials[d].add(n)
            emit(f,{**r,**a,"identity_validated":False})
    stop_counts=C.Counter();scope_counts=C.Counter();group_counts=C.Counter();seen=set()
    category=C.defaultdict(C.Counter);company=C.defaultdict(set);code_drugs=C.defaultdict(set);code_targets=C.defaultdict(set)
    active_company=C.defaultdict(set);active_drug=C.defaultdict(set);active_target=C.defaultdict(set)
    known_pairs=set(); all_pairs=set(); matched_mech=set(); mapped=0; with_asset=0; with_mechanism=0; known_pair_trials=0
    matched_categories=set();all_company_names=set()
    with (out/"trial_landscape.jsonl").open("w",encoding="utf-8") as f:
        for r in jsonl(synthesis/"trial_gap_review_queue.jsonl"):
            n=r["nct_id"]
            if n in seen:raise ValueError("duplicate trial")
            seen.add(n); group=next((g for g,states in GROUPS.items() if r["status"] in states),None)
            if group is None:raise ValueError("unrecognized status")
            group_counts[group]+=1
            disease=[disease_resolve(x,oi,terms) for x in r["conditions"]]
            # Add only single-code candidates from ontology labels; conflicts remain review-only.
            old=set(r["candidate_codes"]); extra={x["unique_code_candidate"] for x in disease if x.get("unique_code_candidate")}
            healthy=bool(disease) and all(x["status"]=="healthy_label" for x in disease)
            codes=sorted(old|extra) if not healthy else []
            scope="healthy_only_label" if healthy else "candidate_scope_conflict_or_multicode" if len(codes)>1 else "candidate_scope_review" if codes else "unresolved_scope"
            scope_counts[scope]+=1
            mapped+=bool(codes);matched_categories.update(codes)
            ds=sorted(trial_drugs.get(n,set())); with_asset+=bool(ds)
            md=sorted(d for d in ds if mo[d]);with_mechanism+=bool(md);matched_mech.update(md)
            efo={i for x in disease for i in x["disease_ids"]}
            pairs=[{"drug_id":d,"disease_id":e,"max_clinical_stage":indications[d,e]} for d in ds for e in sorted(efo) if (d,e) in indications]
            known_pair_trials+=bool(pairs);known_pairs.update((x["drug_id"],x["disease_id"]) for x in pairs)
            all_pairs.update((d,e) for d in ds for e in efo)
            org={x["name"] for x in r["reported_industry_roles"] if x.get("name")}
            all_company_names.update(org)
            tcues=stop_cues(r["reported_stop_reason"]) if group=="stopped" else []
            stop_counts.update(tcues)
            geneids={t for d in md for z in mo[d] for t in (z["targets"] or [])}
            for c in codes:
                category[c][group]+=1;company[c].update(org);code_drugs[c].update(ds);code_targets[c].update(geneids)
                if group=="active":active_company[c].update(org);active_drug[c].update(ds);active_target[c].update(geneids)
            emit(f,{"nct_id":n,"status":r["status"],"phases":r["phase"],"conditions":r["conditions"],
                "scope_status":scope,"prior_candidate_codes":sorted(old),"new_ontology_context":disease,"candidate_codes":codes,
                "reported_industry_roles":r["reported_industry_roles"],"experimental_arm_drug_name_candidates":ds,
                "drugs_with_source_mechanism":md,"source_target_ids":sorted(geneids),"direct_source_indication_pair_candidates":pairs,
                "stop_reason_reported":r["reported_stop_reason"],"stop_reason_cues_not_adjudicated":tcues,
                "origin_evidence_status":r["origin_evidence_status"],"trial_context_sha256":r["evidence_context_sha256"],
                "asset_indication_causality_validated":False,"novelty_validated":False})
    if len(seen)!=source["clinical_unique_trials"]:raise ValueError("trial loss")
    if set(trial_drugs)-seen:raise ValueError("orphan trial asset links")
    write(out/"drug_mechanism_registry.json",[{**drugs[d],"mechanisms":mo[d],"source_url":"https://platform.opentargets.org/drug/"+d,
              "trial_count":len(drug_trials[d]),"trial_specific_mechanism_validated":False} for d in sorted(drug_trials)])
    gset={t for d in matched_mech for r in mo[d] for t in (r["targets"] or [])}
    write(out/"target_pathway_registry.json",[{"id":t,"annotation":targets.get(t),"source_url":"https://platform.opentargets.org/target/"+t,
              "pathway_is_disease_specific":False} for t in sorted(gset)])
    write(out/"icd_landscape.json",[{"code":r["code"],"label":r["label"],"special":r["non_disease_or_special"],
        "trial_counts":dict(category[r["code"]]),"industry_names":sorted(company[r["code"]]),
        "candidate_drugs":sorted(code_drugs[r["code"]]),"candidate_target_ids":sorted(code_targets[r["code"]]),
        "active_industry_names":sorted(active_company[r["code"]]),"active_candidate_drugs":sorted(active_drug[r["code"]]),
        "active_candidate_target_ids":sorted(active_target[r["code"]]),"scope_and_competition_validated":False} for r in m])
    summary={"release":RELEASE,"source_synthesis":source.get("clinical_actions_run_id"),"trials":len(seen),"group_counts":dict(group_counts),
        "scope_counts":dict(scope_counts),"mapped_candidate_trials":mapped,"mapped_candidate_categories":len(matched_categories),
        "prior_mapped_candidate_categories":source["mapped_candidate_categories"],"prior_mapped_candidate_trials":len(seen)-source["trial_review_requirement_counts"]["condition_and_cohort_mapping"],
        "asset_name_resolution":dict(asset_count),"unique_drug_identity_candidates":len(drug_trials),
        "trials_with_unique_name_drug_candidates":with_asset,"trials_with_source_mechanism_candidates":with_mechanism,
        "drugs_with_source_mechanism_candidates":len(matched_mech),"source_target_ids":len(gset),"target_ids_with_annotation":sum(t in targets for t in gset),
        "trials_with_direct_source_indication_pair_candidates":known_pair_trials,"direct_source_indication_pairs":len(known_pairs),
        "all_colisted_drug_ontology_pairs":len(all_pairs),"registered_industry_name_strings":len(all_company_names),
        "stop_reason_cues_nonexclusive":dict(stop_counts),"icd_categories":len(m),"validated_novelty":0,
        "validated_trial_mechanisms":0,"validated_clinical_failures":0}
    write(out/"summary.json",summary);write(out/"source_provenance.json",provenance)
    print("ICD_CLINICAL_MECHANISM_LANDSCAPE",json.dumps(summary,sort_keys=True),flush=True)
    return summary
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--synthesis",type=Path,required=True);p.add_argument("--datasets",type=Path,required=True);p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();provenance=prepare(a.datasets);build(a.synthesis,a.datasets,a.output,provenance)
if __name__=="__main__":main()
