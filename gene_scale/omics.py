"""Consume v2 bundle locally; never send experiment data to a public service."""
import argparse,csv,pathlib,math
from gene_scale.scale import verify_bundle
from gene_kb import collect as kb
from gene_kb.interpret import join

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--bundle",type=pathlib.Path,required=True)
    p.add_argument("--deg",required=True)
    p.add_argument("--out",required=True)
    p.add_argument("--taxid",type=int,required=True)
    p.add_argument("--fdr",type=float,default=.05)
    p.add_argument("--min-abs-logfc",type=float,default=1)
    a=p.parse_args()
    if not 0<a.fdr<=1 or not math.isfinite(a.min_abs_logfc) or a.min_abs_logfc<0: p.error("Invalid thresholds")
    m=verify_bundle(a.bundle)
    with open(a.deg,encoding="utf-8-sig",newline="") as f:
        r=csv.DictReader(f,delimiter="\t")
        if not {"symbol","log2FoldChange","padj"}.issubset(r.fieldnames or []): p.error("Missing DEG columns")
        rows=list(r)
        added=["gene_id","match_status","direction","tags","candidate_pmids","linked_pmid_count","interpretation_status"]
        if set(added)&set(r.fieldnames): p.error("Output column collision")
        fields=list(r.fieldnames)+added
    genes=[]
    edges=[]
    symbols={r["symbol"].strip().casefold() for r in rows}
    for shard in m["shards"]:
        matched=[g for g in kb.read_rows(a.bundle/shard/"genes.jsonl") if g["taxid"]==a.taxid and g["official_symbol"].casefold() in symbols]
        ids={g["gene_id"] for g in matched}
        genes.extend(matched)
        if ids:
            with open(a.bundle/shard/"gene_paper_edges.jsonl",encoding="utf-8") as f:
                for line in f:
                    e=__import__("json").loads(line)
                    if e["gene_id"] in ids and e["metadata_selected"]: edges.append(e)
    with open(a.out,"w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t")
        w.writeheader()
        w.writerows(join(rows,genes,edges,a.taxid,a.fdr,a.min_abs_logfc))
if __name__=="__main__": main()
