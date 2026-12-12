"""Identity-based ICD evidence growth and exploratory candidate turnover.
Recompute both source checkpoints with the same current readout code.
No model training, external requests, or scientific novelty claims.
"""
import argparse, collections as C, json
from pathlib import Path

VERSION=1
SCREENED={"candidate_gap","no_screening_gap"}
ANCHORED={"source_reviewed_study_scope","literal_title_anchor_review",
          "exact_mesh_anchor_review","reference_scheme_disease_title_review"}

def key(r):
    return (r["code"],r["family"],r["research_type"])

def snapshot(source_run,index,records,scope,registry,transfers,subtype):
    from icd_molecular_subtype import complete
    if not set(records)<=set(index):raise ValueError("unindexed records")
    typing={r["pmid"] for r in subtype["paper_evidence"]}
    papers={}
    for pmid,r in records.items():
        s=r.get("research_structure") or {}
        papers[pmid]={"abstract":bool(r.get("abstract_available")),
            "structured":s.get("status")=="section_cues_extracted",
            "mechanism":bool(r.get("abstract_mechanism_cues")),
            "limitation":bool(r.get("limitation_term_cues")),
            "subtype_extracted":complete(r),"typing_cues":pmid in typing,
            "abstract_sha256":r.get("abstract_sha256")}
    slots=[{k:r.get(k) for k in ("code","family","research_type","screen_status","comparison_scope",
        "exact_query_sha256","observed","expected","ratio","conditional_ratio")}
        for r in registry["slots"]]
    if len({key(r) for r in slots})!=len(slots):raise ValueError("duplicate slots")
    dossiers=[{k:r[k] for k in ("code","family","research_type","donor_method_review_leads",
        "target_scope_anchored_abstracts","same_chapter_status","leave_one_out_supported")}
        |{"dataset_ids":sorted({d["id"] for d in r["target_dataset_references"]})}
        for r in transfers["dossiers"]]
    if len({key(r) for r in dossiers})!=len(dossiers) or {key(r) for r in dossiers}!={key(r) for r in slots if r["screen_status"]=="candidate_gap"}:
        raise ValueError("candidate evidence mismatch")
    return {"schema":VERSION,"source_run":source_run,
        "pmids":sorted(index,key=int),"papers":papers,
        "linked_codes":sorted({l["code"] for r in index.values() for l in r["links"]}),
        "anchored_pairs":sorted({(r["pmid"],r["code"]) for r in scope["paper_scope_links"] if r["status"] in ANCHORED}),
        "slots":slots,"dossiers":dossiers,"new_pubmed_requests":0,"validated_novelty":0}

def changes(before,after):
    a,b=set(before),set(after)
    return {"previous":len(a),"current":len(b),"added":len(b-a),"removed":len(a-b),
        "retained":len(a&b),"net":len(b)-len(a)}

def compare(current,previous=None):
    if current["schema"]!=VERSION:raise ValueError("unsupported current schema")
    if previous is None:
        return {"source_run":current["source_run"],"previous_source_run":None,
            "status":"no_comparable_previous_checkpoint","current_counts":{
                "pmids":len(current["pmids"]),"enriched":len(current["papers"]),
                "candidates":len(current["dossiers"])},"new_pubmed_requests":0,"validated_novelty":0}
    if previous["schema"]!=VERSION or previous["source_run"]==current["source_run"]:
        raise ValueError("invalid comparison checkpoint")
    a={key(r):r for r in previous["slots"]};b={key(r):r for r in current["slots"]}
    if len(a)!=len(previous["slots"]) or len(b)!=len(current["slots"]) or set(a)!=set(b):raise ValueError("research slot scope changed")
    metrics={"pmids":changes(previous["pmids"],current["pmids"]),
        "enriched":changes(previous["papers"],current["papers"]),
        "linked_codes":changes(previous["linked_codes"],current["linked_codes"]),
        "anchored_paper_code_pairs":changes(map(tuple,previous["anchored_pairs"]),map(tuple,current["anchored_pairs"]))}
    for field in ("abstract","structured","mechanism","limitation","subtype_extracted","typing_cues"):
        metrics[field]=changes((p for p,r in previous["papers"].items() if r[field]),
            (p for p,r in current["papers"].items() if r[field]))
    metrics["screened_slots"]=changes((k for k,r in a.items() if r["screen_status"] in SCREENED),
        (k for k,r in b.items() if r["screen_status"] in SCREENED))
    old={k for k,r in a.items() if r["screen_status"]=="candidate_gap"}
    new={k for k,r in b.items() if r["screen_status"]=="candidate_gap"}
    metrics["candidates"]=changes(old,new)
    ad={key(r):r for r in previous["dossiers"]};bd={key(r):r for r in current["dossiers"]}
    for field in ("donor_method_review_leads","target_scope_anchored_abstracts","dataset_ids"):
        metrics["candidates_with_"+field]=changes((k for k,r in ad.items() if r[field]),(k for k,r in bd.items() if r[field]))
    events=[]
    for k in sorted(old|new):
        x,y=a[k],b[k]
        identity=bool(x["exact_query_sha256"] and (x["comparison_scope"],x["exact_query_sha256"])==(y["comparison_scope"],y["exact_query_sha256"]))
        event=("entered" if k not in old else "exited" if k not in new else
               "retained_same_query" if identity else "retained_changed_query_review")
        events.append({"code":k[0],"family":k[1],"research_type":k[2],"event":event,
            "same_query_identity":identity,"previous":x,"current":y,
            "previous_dossier":ad.get(k),"current_dossier":bd.get(k),
            "validated_novelty":False})
    p0,p1=previous["papers"],current["papers"]
    common=set(p0)&set(p1)
    backfilled=sorted((p for p in common if not p0[p]["structured"] and p1[p]["structured"]),key=int)
    return {"source_run":current["source_run"],"previous_source_run":previous["source_run"],
        "status":"same_analysis_code_comparison","metrics":metrics,
        "structured_backfill_existing_pmids":backfilled,
        "new_sampled_pmids":sorted(set(current["pmids"])-set(previous["pmids"]),key=int),
        "removed_sampled_pmids":sorted(set(previous["pmids"])-set(current["pmids"]),key=int),
        "candidate_event_counts":dict(C.Counter(r["event"] for r in events)),
        "candidate_events":events,"new_pubmed_requests":0,"validated_novelty":0}

def main():
    p=argparse.ArgumentParser();p.add_argument("--current",type=Path,required=True)
    p.add_argument("--previous",type=Path);p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    r=compare(json.loads(a.current.read_text()),json.loads(a.previous.read_text()) if a.previous else None)
    a.output.write_text(json.dumps(r,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print("ICD_LEARNING_GROWTH",json.dumps({k:v for k,v in r.items() if k not in {"candidate_events","new_sampled_pmids","removed_sampled_pmids","structured_backfill_existing_pmids"}},ensure_ascii=False))
    print("ICD_CANDIDATE_TURNOVER",json.dumps([
        {"code":e["code"],"research_type":e["research_type"],"event":e["event"],
         "previous_status":e["previous"]["screen_status"],"current_status":e["current"]["screen_status"],
         "previous_ratio":e["previous"]["ratio"],"current_ratio":e["current"]["ratio"]}
        for e in r.get("candidate_events",[])],ensure_ascii=False))
if __name__=="__main__":main()
