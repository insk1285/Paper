"""Offline ICD research workbench. No network or scientific gate promotion."""
import argparse
import collections as C
import hashlib
import json
import math
from pathlib import Path
from icd_baseline_followup import build, keyed, integer, read_csv, read_json, write_csv
from icd_evidence_guard import audit as role_audit

B="48265583773"
O="48264663303"
A="48281236248"
Q="48262035004"
P="48296872962"
G="48365495817"
I="48299731586"
METRICS=("total","2016_2020","2021_2025","2026_ytd")
TARGETS=("H40","J45","C34")
CHAPTERS=("I","II","III","IV","V","VI","VII","VIII","IX","X","XI","XII","XIII","XIV","XV","XVI","XVII","XVIII","XIX","XX","XXI","XXII")
GAP_TYPES={
    "gwas_eas":"population","gwas_eur_eas":"population","pqtl_mr":"causal",
    "mr_coloc":"causal","eqtl_tissue":"mechanism","gwas_single_cell":"multi_omics",
    "single_cell_spatial":"multi_omics","olink_biomarker":"technology",
    "proteomics_metabolomics":"multi_omics","omics_independent_validation":"validation",
    "biomarker_prognosis":"clinical","drug_target_mr":"causal",
}
def emit(out,name,data):
    (out/name).write_text(json.dumps(data,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")

def csvout(out,name,rows,fields=None):
    write_csv(out/name,rows,fields or list(rows[0]))

def inputs(root):
    m=read_json(root/B/"full-icd-manifest/manifest.json")
    counts=read_csv(root/B/"full-icd-results/icd_pubmed_counts.csv")
    review=read_csv(root/A/"baseline-audit/baseline_query_review.csv")
    queue=read_csv(root/A/"baseline-audit/baseline_repair_queue.csv")
    assert m["category_count"]==len(keyed(m["rows"]))==len(keyed(counts))==len(keyed(queue))==2090
    assert set(keyed(m["rows"]))==set(keyed(counts))==set(keyed(queue))
    assert all(r["snapshot_date"]==m["snapshot_date"] for r in counts)
    return m,counts,review,queue

def mapping(root,m,counts):
    return build(m,read_json(root/O/"icd-ontology-crosswalk/out/lexical/mesh_candidates.json"),
        read_json(root/O/"icd-ontology-crosswalk/results/ontology_crosswalk.json"),
        counts,read_json(root/B/"full-icd-results/summary.json"),int(B),int(O))

def quality(root,out):
    m,counts,review,queue=inputs(root)
    plan,mapping_review,_,_=mapping(root,m,counts)
    ready=keyed(plan["rows"]); mapped=keyed(mapping_review); rows=[]
    actions={"phrase_not_found":"review_synonyms_and_scope","no_hits_notice":"verify_zero_with_alternate_terms",
        "missing_or_error":"recover_exact_query"}
    seen=set()
    for r in review:
        k=(r["code"],r["metric"])
        if k in seen:raise ValueError("duplicate review key")
        seen.add(k)
        c=r["code"]; status=r["classification"]; scope=mapped[c]["query_plan_status"]
        rows.append({**r,"action":"special_scope_review" if r["special_scope"]=="True" else actions.get(status,"inspect_warning"),
            "mapping_plan_status":scope,"provisional_query_base":ready[c]["query_base"] if c in ready else "",
            "validated_mapping":False,"verified_zero":False})
    classes=C.Counter(r["classification"] for r in rows)
    assert classes=={"phrase_not_found":4095,"no_hits_notice":649,"missing_or_error":1145}
    csvout(out,"query_quality_queue.csv",rows)
    csvout(out,"mapping_inventory.csv",mapping_review)
    return {"queries_reviewed":len(rows),"classes":dict(classes),"clean_queries":8360-len(rows),
        "candidate_mapping_codes":len(ready),"verified_mapping_codes":0,"scope_decisions":dict(C.Counter(r["decision"] for r in queue))}

def profile(root,out):
    m,counts,review,queue=inputs(root)
    c=keyed(counts);q=keyed(queue);issues={(r["code"],r["metric"]):r["classification"] for r in review}
    rows=[];ch=[]
    for r in m["rows"]:
        code=r["code"];b=c[code];values={k:None if (code,k) in issues else integer(b,k) for k in METRICS}
        status={k:issues.get((code,k),"clean") for k in METRICS}
        total,past,recent,ytd=(values[k] for k in METRICS)
        valid=all(n is not None for n in (total,past,recent,ytd)) and past+recent+ytd<=total
        growth=recent/past if valid and past>0 else None
        rows.append({"code":code,"label":r["label"],"chapter":r["chapter"],"block":r.get("parent"),
            "scope":"special_review" if r["non_disease_or_special"] else "disease_priority",
            "query_type":b["mapping_status"],"decision":q[code]["decision"],**values,
            **{k+"_status":v for k,v in status.items()},"internally_consistent":valid,
            "growth_ratio":growth,"mapping_validated":False})
    for chapter in CHAPTERS:
        items=[r for r in rows if r["chapter"]==chapter]
        ch.append({"chapter":chapter,"categories":len(items),"blocks":len({r["block"] for r in items}),
            "disease_priority":sum(r["scope"]=="disease_priority" for r in items),
            "special_review":sum(r["scope"]=="special_review" for r in items),
            "consistent_baseline":sum(r["internally_consistent"] for r in items)})
    assert sum(r["disease_priority"] for r in ch)==1298 and sum(r["special_review"] for r in ch)==792
    csvout(out,"disease_profiles.csv",rows);csvout(out,"chapter_inventory.csv",ch)
    return {"categories":len(rows),"chapters":len(ch),"blocks":len({(r["chapter"],r["block"]) for r in rows}),
        "disease_priority":1298,"special_review":792,"consistent_baselines":sum(r["internally_consistent"] for r in rows),
        "mapping_validated":0,"note":"Counts are provisional search hits; do not sum overlapping ICD counts."}

def paper_identity(records):
    # Group records transitively by PMID or DOI; never merge on title alone.
    parent=list(range(len(records)));owner={}
    def find(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    for i,r in enumerate(records):
        ids=[]
        if r.get("pmid"):ids.append("pmid:"+str(r["pmid"]).strip())
        if r.get("doi"):
            doi=str(r["doi"]).strip().lower().removeprefix("https://doi.org/").removeprefix("doi:")
            if doi:ids.append("doi:"+doi)
        for ident in ids:
            if ident in owner:parent[find(i)]=find(owner[ident])
            else:owner[ident]=i
    groups=C.defaultdict(list)
    for i,r in enumerate(records):groups[find(i)].append(r)
    return list(groups.values())

def papers(root,out):
    packets=read_json(root/P/"icd-abstract-review-pilot/abstract_review.json")
    records=[];links=[]
    for p in packets:
        for group in p["papers"]:
            for r in group["records"]:
                records.append({**r,"code":p["code"],"question":p["question"]})
    groups=paper_identity(records)
    for group in groups:
        ids=sorted({("pmid:"+str(r["pmid"])) for r in group if r.get("pmid")}|{("doi:"+r["doi"].strip().lower().removeprefix("https://doi.org/").removeprefix("doi:")) for r in group if r.get("doi")})
        ident=ids[0] if ids else "unidentified:"+str(len(links))
        for r in group:
            links.append({"paper_id":ident,"identifiers":ids,"code":r["code"],"question":r["question"],
                "title":r["title"],"source":r["source"],"abstract_available":r["abstract_available"],
                "method_cues":sorted(k for k,v in r["method_term_cues"].items() if v),
                "priority":r["priority"],"limitations_cue_present":r["limitations_cue_present"],
                "identity_conflict":sum(x.startswith("pmid:") for x in ids)>1 or sum(x.startswith("doi:") for x in ids)>1,
                "manual_review_required":True,"novelty_validated":False})
    emit(out,"paper_method_links.json",links)
    return {"packets":len(packets),"sampled_packet_papers":sum(p["sampled_papers"] for p in packets),
        "record_links":len(links),"deduplicated_paper_groups":len(groups),
        "potential_overlap_links":sum(r["priority"]=="potential_overlap_review" for r in links),
        "distinct_method_cues":len({k for r in links for k in r["method_cues"]}),"manual_reviewed_papers":0}

def gaps(root,out):
    q=read_csv(root/Q/"icd-question-results/question_counts.csv")
    archived=read_json(root/G/"icd-archived-review/archived_review.json")
    by={(r["code"],r["question"]):r for r in archived["question_comparisons"]}
    assert len(q)==144 and len(by)==142
    rows=[]
    for r in q:
        k=r["code"],r["question"];a=by.get(k)
        rows.append({"code":k[0],"question":k[1],"gap_type":GAP_TYPES.get(k[1],"unclassified"),
            "screen_status":a["status"] if a else "hold_invalid_or_missing",
            "observed":a["observed"] if a else None,"expected":a["expected"] if a else None,
            "ratio":a["ratio"] if a else None,"same_chapter_peers":a["same_chapter_peers"] if a else None,
            "peer_codes":a["peer_codes"] if a else [],"mapping_validated":False,"novelty_validated":False})
    tech=[{"code":r["code"],"question":r["technology"],"gap_type":"technology",
        "screen_status":r["status"],"observed":int(r["observed"]),"expected":float(r["expected_peer_scaled"]),
        "ratio":float(r["observed_expected_ratio"]),"same_chapter_peers":int(r["same_chapter_peers"]),
        "peer_codes":r["peer_codes"].split(";"),"mapping_validated":False,"novelty_validated":False}
        for r in archived["technology_gaps"]]
    emit(out,"question_gap_inventory.json",rows);emit(out,"technology_gap_candidates.json",tech)
    return {"question_rows":len(rows),"question_status":dict(C.Counter(r["screen_status"] for r in rows)),
        "question_types":dict(C.Counter(r["gap_type"] for r in rows)),"technology_candidates":len(tech),
        "provisional_candidates":sum(r["screen_status"]=="candidate_gap" for r in rows+tech),
        "validated_novelty":0,"note":"Archived comparisons only; no new gap inference from missing data."}

def feasibility(root,out):
    packets=read_json(root/I/"icd-integrated-review/integrated_review.json")["review_packets"]
    a=role_audit(packets)
    emit(out,"dataset_role_review.json",a)
    roles=C.defaultdict(list)
    for r in a["roles"]:roles[(r["code"],r["question"])].append(r)
    rows=[]
    for p in packets:
        k=p["code"],p["question"];rs=roles[k]
        rows.append({"code":k[0],"question":k[1],"required_roles":len(rs),
            "roles_with_metadata":sum(bool(r["sources"]) for r in rs),
            "verified_roles":0,"dataset_access_verified":False,"independence_verified":False,
            "status":"hold","novelty_validated":False})
    csvout(out,"research_feasibility_queue.csv",rows)
    assert len(rows)==144 and len(a["roles"])==384
    return {"packets":len(rows),"roles":len(a["roles"]),"metadata_dispositions":a["summary"]["metadata_dispositions"],
        "verified_roles":0,"verified_dataset_access":0,"validated_novelty":0}

def shortlist(plan,review,peers,limit=100):
    by=keyed(plan["rows"]);rv=keyed(review);peer={(r["code"],r["scope"]):r for r in peers}
    def n(c,scope):return int(peer.get((c,scope),{}).get("peer_count",0))
    selected=[];used=set()
    def add(c,reason):
        if c in by and c not in used and len(selected)<limit:
            r=by[c];used.add(c);selected.append({"rank":len(selected)+1,"code":c,"label":r["label"],
                "chapter":r["chapter"],"block":r.get("parent"),"selection_reason":reason,
                "mapping_status":r["mapping_status"],"baseline_clean":rv[c]["baseline_clean"],
                "chapter_peers":n(c,"chapter"),"block_peers":n(c,"block"),"global_peers":n(c,"global"),
                "mapping_validated":False,"novelty_validated":False})
    for c in TARGETS:add(c,"existing_gap_target")
    for c in TARGETS:
        for scope in ("chapter","block"):
            for p in peer.get((c,scope),{}).get("peer_codes","").split(";"):
                if p:add(p,"provisional_peer:"+c+":"+scope)
    pools={ch:sorted([c for c in by if by[c]["chapter"]==ch and c not in used],
        key=lambda c:(not rv[c]["baseline_clean"],-n(c,"chapter"),-n(c,"block"),-n(c,"global"),c))
        for ch in CHAPTERS[:17]}
    while len(selected)<limit and any(pools.values()):
        for ch in CHAPTERS[:17]:
            if pools[ch]:add(pools[ch].pop(0),"chapter_balanced_provisional_mapping")
    return selected

def priority(root,out):
    m,counts,_,_=inputs(root);plan,review,peers,_=mapping(root,m,counts)
    rows=shortlist(plan,review,peers)
    if not rows:raise ValueError("no provisional mapping candidates")
    csvout(out,"priority_disease_queue.csv",rows)
    emit(out,"priority_mapping_manifest.json",{**plan,"category_count":len(rows),"rows":[keyed(plan["rows"])[r["code"]] for r in rows],
        "note":"Offline priority queue only. Separate live-collection approval, no duplicate requests."})
    return {"requested":100,"selected":len(rows),"mapping_candidates":len(plan["rows"]),"chapter_counts":dict(C.Counter(r["chapter"] for r in rows)),
        "target_codes_selected":[r["code"] for r in rows if r["code"] in TARGETS],"baseline_clean":sum(r["baseline_clean"] for r in rows),
        "mapping_validated":0,"live_queries_started":0}

MODES={"quality":quality,"profile":profile,"papers":papers,"gaps":gaps,"feasibility":feasibility,"priority":priority}
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("mode",choices=MODES)
    p.add_argument("--root",type=Path,default=Path("migration/evidence"));p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    summary=MODES[a.mode](a.root,a.output)
    summary.update({"mode":a.mode,"source_manifest_sha256":hashlib.sha256((a.root/"manifest.json").read_bytes()).hexdigest(),
        "new_network_requests":0,"validated_novelty_claims":0})
    emit(a.output,"summary.json",summary);print("OFFLINE_BATCH_SUMMARY",json.dumps(summary,ensure_ascii=False))
if __name__=="__main__":main()
