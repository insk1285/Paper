"""Pinned official MeSH descriptor review; never promote lexical matches."""
import argparse, collections as C, gzip, hashlib, json
import xml.etree.ElementTree as ET
from pathlib import Path
from icd_literature_screen import download
from icd_mesh_candidates import URL, normalize
from icd_mapping_expansion import text_variants
from icd_baseline_followup import read_json,keyed
from icd_offline_batch import inputs,mapping,O

def index_all(path):
    terms=C.defaultdict(set);desc={}
    with gzip.open(path,"rb") as f:
        for _,e in ET.iterparse(f,events=("end",)):
            if e.tag!="DescriptorRecord":continue
            uid=e.findtext("DescriptorUI");label=e.findtext("DescriptorName/String")
            if uid and label:
                names=sorted({label}|{t.text for t in e.findall("ConceptList/Concept/TermList/Term/String") if t.text})
                desc[uid]={"mesh_id":uid,"mesh_label":label,"trees":[t.text for t in e.findall("TreeNumberList/TreeNumber") if t.text],"entry_terms":names}
                for name in names:
                    if normalize(name):terms[normalize(name)].add(uid)
            e.clear()
    return terms,desc
def exact_hits(row,ont,terms,desc):
    hits=C.defaultdict(set)
    for v in text_variants(row["label"]):
        for uid in terms.get(normalize(v["term"]),[]):hits[uid].add(v["basis"])
    for uid in ont["ontology_mesh_ids"]:
        if uid in desc:hits[uid].add("archived_direct_ontology_chain")
    return [{**desc[uid],"basis":sorted(b),"validated_mapping":False} for uid,b in sorted(hits.items())]
def run(root,out):
    m,counts,_,_=inputs(root);plan,_,_,_=mapping(root,m,counts);ready=keyed(plan["rows"])
    base=root/O/"icd-ontology-crosswalk"
    lex=read_json(base/"out/lexical/mesh_candidates.json")
    ont=keyed(read_json(base/"results/ontology_crosswalk.json")["rows"])
    s={"mode":"mesh","categories":len(m["rows"]),"source_url":URL,"expected_sha256":lex["mesh_sha256"],
       "source_status":"unavailable","source_sha256":None,"candidate_codes":0,"new_candidate_codes":0,
       "validated_mappings":0,"new_pubmed_requests":0}
    try:raw=download(URL,100_000_000)
    except (OSError,ValueError) as e:
        s["source_error"]=str(e);return s
    h=hashlib.sha256(raw).hexdigest();s["source_sha256"]=h
    if h!=s["expected_sha256"]:
        s["source_status"]="hash_mismatch_hold";return s
    path=out/"mesh-source.xml.gz";path.write_bytes(raw)
    terms,desc=index_all(path);path.unlink()
    if len(desc)<1000:raise ValueError("invalid MeSH inventory")
    rows=[]
    for r in m["rows"]:
        candidates=exact_hits(r,ont[r["code"]],terms,desc)
        rows.append({"code":r["code"],"label":r["label"],"special_scope":r["non_disease_or_special"],
            "existing_provisional":r["code"] in ready,"candidates":candidates,"validated_mapping":False})
    assert len(rows)==2090
    (out/"descriptor_candidates.json").write_text(json.dumps(rows,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    s.update(source_status="pinned_source_verified",descriptors=len(desc),
        candidate_codes=sum(bool(r["candidates"]) for r in rows),
        new_candidate_codes=sum(bool(r["candidates"]) and not r["existing_provisional"] for r in rows),
        special_candidate_codes=sum(bool(r["candidates"]) and r["special_scope"] for r in rows))
    return s
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    s=run(Path("migration/evidence"),a.output)
    (a.output/"summary.json").write_text(json.dumps(s,indent=2)+"\n")
    print("MESH_REVIEW_SUMMARY",json.dumps(s))
