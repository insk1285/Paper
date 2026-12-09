"""Local Omics-compatible DEG join. No customer data upload."""
import argparse,csv,math,pathlib
from collections import defaultdict
from gene_kb.collect import read_rows,verify

def direction(logfc,padj,fdr=.05,minimum=1.0):
    if not math.isfinite(logfc) or not math.isfinite(padj) or not 0<=padj<=1: return "not_evaluable"
    if padj>fdr or abs(logfc)<minimum or logfc==0: return "not_DE"
    return "up" if logfc>0 else "down"

def join(rows,genes,edges,taxid,fdr=.05,minimum=1.0):
    index=defaultdict(list)
    refs=defaultdict(set)
    for g in genes:
        if g["taxid"]==taxid and g["status"]=="resolved":
            index[g["official_symbol"].casefold()].append(g)
    for e in edges:
        if e["taxid"]==taxid and e["metadata_selected"]:
            refs[e["gene_id"]].add(e["pmid"])
    for row in rows:
        matches=index[row["symbol"].strip().casefold()]
        g=matches[0] if len(matches)==1 else {}
        try: d=direction(float(row["log2FoldChange"]),float(row["padj"]),fdr,minimum)
        except (TypeError,ValueError): d="not_evaluable"
        yield {**row,"gene_id":g.get("gene_id",""),
            "match_status":"matched" if g else ("ambiguous" if matches else "unmatched"),
            "direction":d,"tags":";".join(g.get("tags",[])),
            "candidate_pmids":";".join(sorted(refs[g.get("gene_id","")],key=int)),
            "linked_pmid_count":g.get("ncbi_link_count",""),
            "interpretation_status":"requires_context_and_evidence_review"}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--deg",required=True)
    p.add_argument("--snapshot",required=True,type=pathlib.Path)
    p.add_argument("--out",required=True)
    p.add_argument("--taxid",required=True,type=int)
    p.add_argument("--fdr",type=float,default=.05)
    p.add_argument("--min-abs-logfc",type=float,default=1.0)
    a=p.parse_args()
    if not 0<a.fdr<=1 or not math.isfinite(a.min_abs_logfc) or a.min_abs_logfc<0: p.error("Invalid thresholds")
    verify(a.snapshot)
    with open(a.deg,encoding="utf-8-sig",newline="") as f:
        reader=csv.DictReader(f,delimiter="\t")
        if not {"symbol","log2FoldChange","padj"}.issubset(reader.fieldnames or []): p.error("Missing required DEG columns")
        added=["gene_id","match_status","direction","tags","candidate_pmids","linked_pmid_count","interpretation_status"]
        if set(added)&set(reader.fieldnames): p.error("Output column collision")
        fields=list(reader.fieldnames)+added
        rows=list(join(reader,read_rows(a.snapshot/"genes.jsonl"),read_rows(a.snapshot/"gene_paper_edges.jsonl"),a.taxid,a.fdr,a.min_abs_logfc))
    with open(a.out,"w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t")
        w.writeheader()
        w.writerows(rows)
if __name__=="__main__": main()
