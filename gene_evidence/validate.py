"""Validate evidence registry without treating AI review as human approval."""
import csv,re,pathlib,argparse
from gene_kb.collect import numeric
STATUS="AI_abstract_reviewed_pending_human"
REQUIRED={"claim_id","anchor_taxid","anchor_gene_id","target_gene_id","pmid","doi","mechanism_tag","study_context","condition","measurement_layer","relation","claim","experimental_basis","deg_interpretation_limit","source_locator","review_status","reviewed_at"}
def validate(path):
    seen=set()
    refs=set()
    with open(path,encoding="utf-8-sig",newline="") as f:
        reader=csv.DictReader(f,delimiter="\t")
        if set(reader.fieldnames or [])!=REQUIRED: raise ValueError("Unexpected registry schema")
        for r in reader:
            if any(not r[k].strip() for k in REQUIRED-{"target_gene_id"}): raise ValueError("Missing evidence field")
            if r["claim_id"] in seen: raise ValueError("Duplicate claim ID")
            seen.add(r["claim_id"])
            if not all(numeric(r[k]) for k in ("anchor_taxid","anchor_gene_id","pmid")) or (r["target_gene_id"] and not numeric(r["target_gene_id"])): raise ValueError("Invalid identifier")
            if r["review_status"]!=STATUS or r["source_locator"]!="abstract": raise ValueError("Unexpected review status")
            if not re.fullmatch(r"10\.\d{4,9}/\S+",r["doi"]): raise ValueError("Invalid DOI")
            refs.add(r["pmid"])
    return {"ai_abstract_reviewed_claims":len(seen),"papers":len(refs),"human_approved_claims":0}
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("path",type=pathlib.Path)
    print(validate(p.parse_args().path))
