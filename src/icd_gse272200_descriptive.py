"""GSE272200 source-audit and descriptive reproduction of 3 preselected genes.
No inferential p-values: donor-pair labels and published cohort counts conflict.
Input: official series matrix metadata and submitter CSV archive (TPM).
"""
import argparse, collections as C, csv, gzip, hashlib, io, json, math, re, statistics as S, tarfile
from pathlib import Path

GENES={"GAD1":"down","SLC32A1":"down","KCNN3":"up"}
REGIONS=("MDMC","MDPC","VA","VLP")
GROUPS=("CON","OCD")

def hash_file(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
    return h.hexdigest()

def metadata(p):
    rows=C.defaultdict(list)
    with gzip.open(p,"rt",encoding="utf-8") as f:
        for line in f:
            if line.startswith("!Sample_"):
                row=next(csv.reader([line],delimiter="\t"))
                rows[row[0]].append(row[1:])
            if line.startswith("!series_matrix_table_begin"):break
    ids=rows["!Sample_geo_accession"][0]
    features={}
    for col in rows["!Sample_characteristics_ch1"]:
        k={v.split(": ",1)[0] for v in col}
        if len(k)==1:features[next(iter(k))]=[v.split(": ",1)[1] for v in col]
    fields=["nucleus","diagnosis group","subject id","subject pair"]
    if len(set(ids))!=len(ids) or any(len(features[k])!=len(ids) for k in fields):
        raise ValueError("metadata alignment failure")
    return {i:dict(zip(fields,v)) for i,v in zip(ids,zip(*(features[k] for k in fields)))}

def expression(archive,meta):
    obs={};ids_by_gene=C.defaultdict(set)
    with tarfile.open(archive) as t:
        for member in t:
            if not member.isfile():continue
            match=re.match(r"(GSM\d+)_.*\.csv\.gz$",Path(member.name).name)
            if not match:raise ValueError("unrecognized file")
            gsm=match[1]
            if gsm not in meta or gsm in obs:raise ValueError("unexpected or duplicate GSM")
            found={}
            with gzip.GzipFile(fileobj=t.extractfile(member)) as z:
                reader=csv.DictReader(io.TextIOWrapper(z,encoding="utf-8-sig"))
                if not {"Name","TPM","Gene ID"}<=set(reader.fieldnames or []):raise ValueError("column mismatch")
                for r in reader:
                    g=r["Name"]
                    if g not in GENES:continue
                    if g in found:raise ValueError("ambiguous gene symbol")
                    v=float(r["TPM"])
                    if not math.isfinite(v) or v<0:raise ValueError("invalid TPM")
                    found[g]=math.log2(1+v);ids_by_gene[g].add(r["Gene ID"])
            if set(found)!=set(GENES):raise ValueError("missing gene")
            obs[gsm]=found
    if set(obs)!=set(meta) or any(len(ids_by_gene[g])!=1 for g in GENES):raise ValueError("incomplete archive or gene ID conflict")
    return obs,{g:next(iter(v)) for g,v in ids_by_gene.items()}

def summarize(meta,obs):
    donor_group={};donor_region={};donor_pairs=C.defaultdict(set);pair_groups=C.defaultdict(lambda:C.defaultdict(set))
    for i,m in meta.items():
        d,r,g,p=(m[k] for k in ("subject id","nucleus","diagnosis group","subject pair"))
        if g not in GROUPS or r not in REGIONS:raise ValueError("unknown group or region")
        if donor_group.setdefault(d,g)!=g or (d,r) in donor_region:raise ValueError("ambiguous donor or repeated donor-region")
        donor_pairs[d].add(p);pair_groups[p][g].add(d);donor_region[d,r]=obs[i]
    n={g:sum(v==g for v in donor_group.values()) for g in GROUPS}
    complete={g:[d for d,gg in donor_group.items() if gg==g and all((d,r) in donor_region for r in REGIONS)] for g in GROUPS}
    def contrast(vals,gene):
        x={g:[v for d,v in vals.items() if donor_group[d]==g] for g in GROUPS}
        if not all(x.values()):raise ValueError("empty group")
        means={g:S.mean(v) for g,v in x.items()}
        diff=means["OCD"]-means["CON"]
        return {"donors":{g:len(v) for g,v in x.items()},"mean_log2_tpm_plus1":means,
                "difference_ocd_minus_control":diff,"direction_agrees_with_published_qpcr":diff<0 if GENES[gene]=="down" else diff>0}
    out={}
    for gene in GENES:
        per={r:contrast({d:donor_region[d,r][gene] for d in donor_group if (d,r) in donor_region},gene) for r in REGIONS}
        avg={d:S.mean(donor_region[d,r][gene] for r in REGIONS) for g in GROUPS for d in complete[g]}
        out[gene]={"published_direction":GENES[gene],"regions":per,"complete_four_region_donor_average":contrast(avg,gene)}
    return {"samples":len(meta),"donors_by_group":n,"complete_four_region_donors":{g:len(v) for g,v in complete.items()},
            "pair_labels":len(pair_groups),"pair_labels_not_one_donor_per_group":sum(any(len(v[g])!=1 for g in GROUPS) for v in pair_groups.values()),
            "donors_multiple_pair_labels":sum(len(v)>1 for v in donor_pairs.values()),"gene_results":out,
            "analysis":"Exploratory descriptive same-source bulk TPM, log2(TPM+1), group means within region and complete four-region donor averages. No pair matching, hypothesis test or covariate adjustment. Published qPCR measurement differs; not independent replication.",
            "published_analysis_cohort_verified":False,"independent_validation":False,"validated_novelty":False}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--metadata",type=Path,required=True);p.add_argument("--archive",type=Path,required=True);p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();meta=metadata(a.metadata);obs,genes=expression(a.archive,meta);out=summarize(meta,obs)
    out.update(source_metadata_sha256=hash_file(a.metadata),source_archive_sha256=hash_file(a.archive),
               source_archive_bytes=a.archive.stat().st_size,ensembl_ids=genes)
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(out,sort_keys=True),flush=True)
if __name__=="__main__":main()
