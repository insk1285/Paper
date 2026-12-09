"""Screen linked literature for review; never treat pattern matches as biological claims."""
import argparse, collections, hashlib, json, pathlib, re
from gene_kb import collect as kb

VERSION="1.0.0"
PATTERNS={
    "transcript_measurement":r"\b(?:RNA[- ]?seq|transcriptom\w*|qRT[- ]?PCR|RT[- ]?qPCR|mRNA|transcript levels?)\b",
    "expression_change":r"\b(?:up[- ]?regulat\w*|down[- ]?regulat\w*|differential(?:ly)? express\w*|increased expression|decreased expression|expression levels?)\b",
    "perturbation":r"\b(?:knock[- ]?out|knock[- ]?down|overexpress\w*|CRISPR|siRNA|shRNA|gene silencing|loss[- ]of[- ]function|gain[- ]of[- ]function)\b",
    "mechanism":r"\b(?:regulat\w*|mediat\w*|inhibit\w*|activat\w*|phosphorylat\w*|bind\w*|interact\w*)\b",
    "human_context":r"\b(?:human|patients?|clinical|cohort)\b",
    "animal_context":r"\b(?:mouse|mice|murine|rats?|zebrafish)\b",
    "cell_context":r"\b(?:cell lines?|cultured cells?|primary cells?|organoids?|in vitro)\b",
    "review_article":r"\b(?:review|meta-analysis|systematic review)\b",
}
def abstract_records(pmids):
    out={}
    for batch in kb.chunks(sorted(set(pmids),key=int),40):
        query="("+" OR ".join("EXT_ID:"+p for p in batch)+") AND SRC:MED"
        data=kb.request(kb.EPMC,{"query":query,"format":"json","resultType":"core","pageSize":100})
        if "resultList" not in data or data.get("hitCount",0)>100: raise ValueError("Invalid Europe PMC response")
        for row in data["resultList"]["result"]:
            p=kb.numeric(row.get("pmid"))
            if p in batch and row.get("source")=="MED": out[p]=row
    return out

def plain(value):
    return re.sub(r"<[^>]*>"," ",value or "")

def mention(symbol,text):
    # Exact case-sensitive token only. Common-word symbols still require review.
    return bool(re.search(r"(?<![A-Za-z0-9_])"+re.escape(symbol)+r"(?![A-Za-z0-9_])",text))

def flags(text):
    return sorted(k for k,p in PATTERNS.items() if re.search(p,text,re.I))

def screen(gene,paper,pmid):
    title=plain(paper.get("title"))
    abstract=plain(paper.get("abstractText"))
    text=title+" "+abstract
    title_match=mention(gene["official_symbol"],title)
    abstract_match=mention(gene["official_symbol"],abstract)
    found=flags(text)
    review_types=paper.get("pubTypeList") or {}
    types=review_types.get("pubType",[]) if isinstance(review_types,dict) else []
    review=any("review" in x.lower() or "meta-analysis" in x.lower() for x in types)
    # Only a screening heuristic, not an evidence grade.
    direct=title_match or abstract_match
    if not paper: status="metadata_missing"
    elif not abstract: status="abstract_missing"
    elif review: status="review_article"
    elif direct and "perturbation" in found and "transcript_measurement" in found: status="priority_perturbation_transcript"
    elif direct and "expression_change" in found and "transcript_measurement" in found: status="priority_expression_transcript"
    elif direct: status="symbol_mentioned"
    else: status="symbol_not_detected"
    return {"taxid":gene["taxid"],"gene_id":gene["gene_id"],"symbol":gene["official_symbol"],
            "pmid":pmid,"title_exact_symbol":title_match,"abstract_exact_symbol":abstract_match,
            "abstract_available":bool(abstract),"publication_types":types,"heuristic_flags":found,
            "screening_status":status,"claim_status":"not_curated","review_status":"unreviewed",
            "abstract_sha256":hashlib.sha256(abstract.encode()).hexdigest() if abstract else None,
            "source":"Europe PMC","source_url":"https://europepmc.org/article/MED/"+pmid}

def run(snapshot,out):
    manifest=kb.verify(snapshot)
    genes={(g["taxid"],g["gene_id"]):g for g in kb.read_rows(snapshot/"genes.jsonl") if g["status"]=="resolved"}
    selected=[e for e in kb.read_rows(snapshot/"gene_paper_edges.jsonl") if e["metadata_selected"]]
    pmids={e["pmid"] for e in selected}
    papers=abstract_records(pmids)
    rows=[screen(genes[(e["taxid"],e["gene_id"])],papers.get(e["pmid"],{}),e["pmid"]) for e in selected]
    out.mkdir(parents=True,exist_ok=True)
    kb.write_rows(out/"screening.jsonl",rows)
    summary={"schema_version":VERSION,"snapshot_manifest_sha256":hashlib.sha256((snapshot/"manifest.json").read_bytes()).hexdigest(),
        "input_unique_pmids":len(pmids),"retrieved_metadata":len(papers),
        "papers_with_abstract":sum(bool(plain(p.get("abstractText"))) for p in papers.values()),
        "gene_paper_pairs":len(rows),"screening_status_counts":dict(collections.Counter(r["screening_status"] for r in rows)),
        "flag_counts":dict(collections.Counter(f for r in rows for f in r["heuristic_flags"])),
        "curated_claims":0,"screening_sha256":hashlib.sha256((out/"screening.jsonl").read_bytes()).hexdigest()}
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(summary),flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--snapshot",required=True,type=pathlib.Path)
    p.add_argument("--out",required=True,type=pathlib.Path)
    a=p.parse_args()
    run(a.snapshot,a.out)

if __name__=="__main__": main()
