"""Validate completed acquisition and route all source candidates by disease.
Trial-linked code is a candidate, not a validated paper scope or scientific claim.
"""
import argparse, collections as C, hashlib, json, re
from pathlib import Path
from icd_other_linked_learning_inventory import load,rows,write,hash_file,canonical_ids_sha

def index(records,key):
    d={}
    for r in records:
        k=r[key]
        if k in d:raise ValueError("duplicate "+key+": "+str(k))
        d[k]=r
    return d

def validate(ids,records,summary,missing_ids):
    if len(ids)!=len(set(ids)) or summary["expected"]!=len(ids) or summary["attempted"]!=len(ids) or not summary["complete"]:
        raise ValueError("incomplete or duplicate input")
    if canonical_ids_sha(ids)!=summary["priority_ids_canonical_sha256"]:raise ValueError("priority identity mismatch")
    a=index(records,"pmid")
    absent=set(ids)-set(a)
    if set(a)-set(ids) or absent!=set(missing_ids) or len(absent)!=summary["xml_missing"]:raise ValueError("missing identity mismatch")
    if len(a)!=summary["returned"] or any(not re.fullmatch(r"[0-9a-f]{64}",r["source_xml_sha256"]) for r in a.values()):raise ValueError("record count or hash mismatch")
    present={i for i,r in a.items() if r["abstract_sections"]}
    if len(present)!=summary["abstracts_present"] or len(a)-len(present)!=summary["xml_without_abstract"]:raise ValueError("abstract count mismatch")
    return a,present,absent

def route_for(original,has_abstracts):
    if original=="retrieve_and_scope_academic_sources":
        return "new_abstract_candidates_scope_review" if has_abstracts else original
    return original

def build(acq,inventory,routefile,prior,out):
    out.mkdir(parents=True,exist_ok=True)
    ids=load(inventory/"priority_abstract_ids.json")
    s=load(acq/"summary.json")
    a,present,absent=validate(ids,rows(acq/"abstract_records.jsonl"),s,load(acq/"missing_pmids.json"))
    if hash_file(inventory/"priority_abstract_ids.json")!=s["source_priority_ids_sha256"]:raise ValueError("raw priority file hash mismatch")
    if hash_file(inventory/"summary.json")!=s["source_inventory_summary_sha256"]:raise ValueError("source inventory hash mismatch")
    if not s["resumed_prefix"]:raise ValueError("expected resumed acquisition")
    prefix=index(rows(prior/"abstract_records.jsonl"),"pmid")
    if set(prefix)!=set(ids[:s["resumed_prefix"]]) or any(a.get(i)!=r for i,r in prefix.items()):
        raise ValueError("resumed prefix content mismatch")
    routes=index(rows(routefile),"code")
    if len(routes)!=1298:raise ValueError("unexpected scope")
    selected={};set_ids=set(ids)
    for r in rows(inventory/"paper_learning_queue.jsonl"):
        if r["pmid"] in set_ids:
            if r["pmid"] in selected or r["route"]!="acquire_singleton_missing_academic_scope":raise ValueError("priority route mismatch")
            selected[r["pmid"]]=r
    if set(selected)!=set_ids:raise ValueError("priority link loss")
    by=C.defaultdict(lambda:C.defaultdict(list));pairs=0
    for i in ids:
        r=selected[i];codes=r["singleton_missing_academic_code_candidates"]
        if not codes or len(codes)!=len(set(codes)) or not set(codes)<=set(routes):raise ValueError("invalid candidate codes")
        state="abstract_available" if i in present else "xml_missing" if i in absent else "xml_without_abstract"
        for c in codes:
            by[c][state].append(i);pairs+=1
    per=[];counts=C.Counter()
    for c,r in sorted(routes.items()):
        v=by[c]
        current=route_for(r["next_route"],bool(v["abstract_available"]));counts[current]+=1
        per.append({"code":c,"label":r["label"],"original_route":r["next_route"],"acquisition_aware_route":current,
            "abstract_candidate_pmids":v["abstract_available"],"metadata_only_pmids":v["xml_without_abstract"],"missing_xml_pmids":v["xml_missing"],
            "scope_validated":False,"scientific_claim_validated":False})
    assert sum(counts.values())==1298
    write(out/"category_abstract_candidates.json",per)
    write(out/"missing_xml_pmids.json",sorted(absent,key=int))
    write(out/"metadata_only_pmids.json",sorted(set(a)-present,key=int))
    summary={"expected":len(ids),"attempted":s["attempted"],"returned":len(a),"abstracts_present":len(present),
        "xml_missing":len(absent),"xml_without_abstract":len(a)-len(present),"resumed_prefix_verified":len(prefix),
        "new_abstracts":len(present)-sum(bool(r["abstract_sections"]) for r in prefix.values()),
        "candidate_codes_with_abstracts":sum(bool(r["abstract_candidate_pmids"]) for r in per),
        "candidate_codes_with_any_requested_pmid":sum(bool(r["abstract_candidate_pmids"] or r["metadata_only_pmids"] or r["missing_xml_pmids"]) for r in per),
        "candidate_code_pmid_pairs":pairs,"acquisition_aware_route_counts":dict(counts),
        "validated_new_disease_coverage":0,"source_scope_review_complete":False,"validated_novelty":0,
        "source_hashes":{"records":hash_file(acq/"abstract_records.jsonl"),"summary":hash_file(acq/"summary.json"),
        "inventory":hash_file(inventory/"paper_learning_queue.jsonl"),"prior_records":hash_file(prior/"abstract_records.jsonl"),"route_snapshot":hash_file(routefile)},
        "notes":"All selected IDs retained. Candidate codes inherit registry linkage and do not assert paper relevance. Original scientific route remains distinct from acquisition-aware queue."}
    write(out/"summary.json",summary)
    print(json.dumps(summary,sort_keys=True),flush=True)
    return summary

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("acq","inventory","routefile","prior","out"):p.add_argument("--"+n,type=Path,required=True)
    v=p.parse_args()
    build(v.acq,v.inventory,v.routefile,v.prior,v.out)
