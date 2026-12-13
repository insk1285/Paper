"""Descriptive re-use of submitter labels in GSE135893.
No independent validation, expression test, or treatment response inference.
Sample_Name is a source key, not a proven independent donor ID.
"""
import argparse, collections as C, csv, gzip, hashlib, json, statistics as S
from pathlib import Path

TARGETS={"KRT5-/KRT17+":"Epithelial","Transitional AT2":"Epithelial",
         "HAS1 High Fibroblasts":"Mesenchymal","Myofibroblasts":"Mesenchymal"}

def aggregate(rows):
    dx_by_sample={}; library_by_sample=C.defaultdict(set); seen=set()
    group_cells=C.Counter(); sample_cells=C.Counter(); pops=C.Counter(); celltypes=C.Counter()
    for r in rows:
        k=r[""]; dx=r["Diagnosis"]; sn=r["Sample_Name"]; lib=r["orig.ident"]
        if not all((k,dx,sn,lib)) or k in seen:raise ValueError("empty identity or duplicate cell")
        seen.add(k)
        if dx_by_sample.setdefault(sn,dx)!=dx:raise ValueError("conflicting diagnosis within sample")
        library_by_sample[sn].add(lib);group_cells[dx]+=1;sample_cells[sn]+=1
        p=r["population"];t=r["celltype"];pops[sn,p]+=1
        if t in TARGETS:
            if p!=TARGETS[t]:raise ValueError("target population mismatch")
            celltypes[sn,t]+=1
    dx_samples=C.defaultdict(list)
    for sn,dx in dx_by_sample.items():dx_samples[dx].append(sn)
    groups={}
    for dx,sns in sorted(dx_samples.items()):
        out={}
        for t,p in TARGETS.items():
            # Report fractions within annotated parent compartment, not whole-lung cell abundance.
            fractions=[100*celltypes[sn,t]/pops[sn,p] for sn in sns if pops[sn,p]>0]
            out[t]={"sample_keys_with_parent_cells":len(fractions),"sample_keys_with_target_cells":sum(celltypes[sn,t]>0 for sn in sns),
                    "median_within_parent_percent":S.median(fractions) if fractions else None,
                    "min_within_parent_percent":min(fractions) if fractions else None,
                    "max_within_parent_percent":max(fractions) if fractions else None,
                    "parent_cells":sum(pops[sn,p] for sn in sns),"target_cells":sum(celltypes[sn,t] for sn in sns)}
        groups[dx]={"sample_keys":len(sns),"cells":group_cells[dx],"target_cell_labels":out}
    lib_sample=C.Counter(l for libs in library_by_sample.values() for l in libs)
    return {"cells":len(seen),"sample_name_keys":len(dx_by_sample),"orig_ident_keys":len(lib_sample),
            "orig_ident_keys_with_multiple_sample_names":sum(v>1 for v in lib_sample.values()),
            "sample_keys_with_multiple_orig_ident":sum(len(v)>1 for v in library_by_sample.values()),
            "groups":groups,"source_labels_only":True,"donor_independence_verified":False,
            "disease_specificity_validated":False,"treatment_response_validated":False,
            "expression_analysis_performed":False,"independent_validation":False,
            "interpretation":"Sample-level proportions of submitter-annotated recovered cells within parent compartment. No new annotation, cell-level p values, differential expression, abundance correction or causal inference. Explant/dissociation and small non-IPF groups limit comparison; NSIP is not automatically SSc."}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--metadata",type=Path,required=True);p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    with gzip.open(a.metadata,"rt",encoding="utf-8-sig") as f:o=aggregate(csv.DictReader(f))
    o.update(source_sha256=hashlib.sha256(a.metadata.read_bytes()).hexdigest(),source_bytes=a.metadata.stat().st_size)
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(o,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(o,sort_keys=True),flush=True)
if __name__=="__main__":main()
