"""Bounded public GEO matrix inspection and descriptive cardiac-arrest pilot.

No E-utilities requests. No subject identifiers or raw expression matrix retained.
Only the four pre-reviewed public series are eligible. An inaccessible file is
reported as unavailable, never as evidence that the dataset does not exist.
"""
import argparse,collections as C,csv,gzip,hashlib,io,json,math,re,statistics,urllib.error,urllib.request
from pathlib import Path

IDS=("GSE92696","GSE29540","GSE19151","GSE13535")
COMPRESSED_LIMIT=64*1024*1024
TEXT_LIMIT=200*1024*1024
CPC=re.compile(r"^neurological outcome \(cerebral performance category\):\s*CPC\s*([1-5])$",re.I)
META={"!Sample_geo_accession","!Sample_title","!Sample_platform_id","!Sample_characteristics_ch1"}

def matrix_url(accession):
    if accession not in IDS:raise ValueError("unreviewed accession")
    group="GSE"+str(int(accession[3:])//1000)+"nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{group}/{accession}/matrix/{accession}_series_matrix.txt.gz"

def download(accession):
    url=matrix_url(accession)
    class NoRedirect(urllib.request.HTTPRedirectHandler):
        def redirect_request(self,*args,**kwargs):return None
    req=urllib.request.Request(url,headers={"User-Agent":"ICDResearchEvidence/1.0","Accept-Encoding":"identity"})
    with urllib.request.build_opener(NoRedirect()).open(req,timeout=90) as response:
        raw=response.read(COMPRESSED_LIMIT+1)
    if len(raw)>COMPRESSED_LIMIT:raise ValueError("compressed size limit")
    return raw

def outcome_groups(meta,columns):
    n=len(columns)
    if n!=22 or meta.get("!Sample_geo_accession")!=[columns]:
        return None,"sample_axis_review_required"
    titles=meta.get("!Sample_title",[])
    if len(titles)!=1 or len(titles[0])!=n or len(set(titles[0]))!=n or not all(re.fullmatch(r"S-\d+",x) for x in titles[0]):
        return None,"unique_sample_title_review_required"
    platforms=meta.get("!Sample_platform_id",[])
    if platforms!=[["GPL10558"]*n]:
        return None,"platform_review_required"
    values=[]
    for j in range(n):
        hits=[CPC.fullmatch(row[j].strip()) for row in meta.get("!Sample_characteristics_ch1",[]) if len(row)==n]
        groups=[int(m.group(1)) for m in hits if m]
        if len(groups)!=1:return None,"explicit_CPC_label_review_required"
        values.append(groups[0])
    if C.Counter(values)!={1:10,4:4,5:8}:
        return None,"CPC_counts_differ_from_source"
    return values,"source_design_and_sample_labels_match"

def effect(row,groups):
    if any(x is None for x in row):return None
    good=[x for x,g in zip(row,groups) if g==1]
    poor=[x for x,g in zip(row,groups) if g in (4,5)]
    df=len(good)+len(poor)-2
    pooled=((len(good)-1)*statistics.variance(good)+(len(poor)-1)*statistics.variance(poor))/df
    if pooled<=0 or not math.isfinite(pooled):return None
    difference=statistics.mean(poor)-statistics.mean(good)
    g=(difference/math.sqrt(pooled))*(1-3/(4*df-1))
    if not math.isfinite(g):return None
    return {"mean_good":round(statistics.mean(good),6),"mean_poor":round(statistics.mean(poor),6),
            "difference_deposited_scale":round(difference,6),"hedges_g_poor_minus_good":round(g,6),
            "n_good":len(good),"n_poor":len(poor)}

def inspect(raw,accession,expected_samples):
    meta=C.defaultdict(list);seen=set();columns=None;groups=None
    in_table=False;closed=False;total=0;complete=0;missing=0;non_numeric=0;duplicates=0
    low=math.inf;high=-math.inf;size=0;effects=[]
    gate="not_selected_for_outcome_pilot"
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as stream:
        while True:
            line=stream.readline(2_000_001)
            if not line:break
            size+=len(line)
            if size>TEXT_LIMIT or len(line)>2_000_000:raise ValueError("matrix decompressed size limit")
            text=line.decode("utf-8",errors="replace").rstrip("\r\n")
            if text.lower()=="!series_matrix_table_begin":
                if in_table or closed:raise ValueError("unexpected duplicate table")
                in_table=True;continue
            if text.lower()=="!series_matrix_table_end":
                if not in_table:raise ValueError("unexpected table end")
                closed=True;in_table=False;continue
            fields=next(csv.reader([text],delimiter="\t"))
            if not fields:continue
            if not in_table:
                if fields[0] in META:meta[fields[0]].append(fields[1:])
                continue
            if columns is None:
                if fields[0]!="ID_REF":raise ValueError("unexpected matrix header")
                columns=fields[1:]
                if not columns or len(columns)!=len(set(columns)) or any(not re.fullmatch(r"GSM\d+",x) for x in columns):
                    raise ValueError("invalid sample axis")
                if accession=="GSE92696":groups,gate=outcome_groups(meta,columns)
                continue
            if len(fields)!=len(columns)+1:raise ValueError("malformed matrix row")
            probe=fields[0]
            if not probe or probe in seen:
                duplicates+=1;continue
            seen.add(probe);total+=1;values=[]
            for x in fields[1:]:
                try:v=float(x)
                except ValueError:
                    v=math.nan
                    if x.strip().lower() not in {"","na","nan","null","n/a"}:non_numeric+=1
                if math.isfinite(v):
                    low=min(low,v);high=max(high,v);values.append(v)
                else:missing+=1;values.append(None)
            if all(x is not None for x in values):complete+=1
            if groups is not None:
                result=effect(values,groups)
                if result:effects.append({"probe_id":probe,**result})
    if not closed or columns is None:raise ValueError("matrix missing complete table")
    axis_ok=len(columns)==expected_samples and meta.get("!Sample_geo_accession")==[columns]
    qc={"accession":accession,"status":"matrix_inspected" if axis_ok and total and not duplicates else "matrix_review_required",
        "source_url":matrix_url(accession),"sha256":hashlib.sha256(raw).hexdigest(),
        "compressed_bytes":len(raw),"decompressed_bytes":size,"sample_columns":len(columns),
        "expected_sample_columns":expected_samples,"sample_axis_matches":axis_ok,
        "unique_probe_rows":total,"complete_numeric_probes":complete,"missing_or_nonfinite_values":missing,
        "non_numeric_values":non_numeric,"duplicate_probe_rows":duplicates,
        "deposited_value_min":low if math.isfinite(low) else None,"deposited_value_max":high if math.isfinite(high) else None,
        "outcome_pilot_gate":gate,"outcome_CPC_counts":dict(C.Counter(groups)) if groups is not None else {},
        "descriptive_probe_effects":0,"validated_gene_links":0,"validated_novelty":0}
    if not axis_ok or duplicates or non_numeric or groups is None or not total:
        effects=[]
    if effects:
        effects.sort(key=lambda r:(-abs(r["hedges_g_poor_minus_good"]),r["probe_id"]))
        qc["descriptive_probe_effects"]=len(effects)
        qc["outcome_pilot_gate"]="descriptive_unadjusted_exploration_only"
        qc["top_descriptive_effects"]=effects[:10]
    return qc,effects

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    registry=json.loads(Path("research/icd/public_dataset_registry.json").read_text())
    selected={r["id"]:r for r in registry if r.get("matrix")}
    if set(selected)!=set(IDS):raise ValueError("unexpected reviewed matrix inventory")
    results=[]
    for accession in IDS:
        try:
            raw=download(accession)
            qc,effects=inspect(raw,accession,selected[accession]["expected_samples"])
            if effects:
                with (a.output/(accession+"_descriptive_probe_effects.csv")).open("w",newline="",encoding="utf-8") as f:
                    w=csv.DictWriter(f,fieldnames=list(effects[0]));w.writeheader();w.writerows(effects)
        except urllib.error.HTTPError as exc:
            qc={"accession":accession,"status":"source_http_hold","http_status":exc.code,"source_url":matrix_url(accession)}
        except (OSError,ValueError,KeyError,EOFError,csv.Error) as exc:
            qc={"accession":accession,"status":"source_or_matrix_review_required",
                "reason":type(exc).__name__,"source_url":matrix_url(accession)}
        results.append(qc)
        print("ICD_GEO_MATRIX",json.dumps(qc,ensure_ascii=False),flush=True)
        # A service-wide rate-limit or denial is not a signal to switch routes.
        if qc.get("http_status") in {403,429,503}:break
    summary={"planned_datasets":len(IDS),"attempted_datasets":len(results),
        "matrix_inspected":sum(r["status"]=="matrix_inspected" for r in results),
        "sample_columns_inspected":sum(r.get("sample_columns",0) for r in results if r["status"]=="matrix_inspected"),
        "descriptive_probe_effects":sum(r.get("descriptive_probe_effects",0) for r in results),
        "validated_independent_cohorts":0,"validated_novelty":0,"new_pubmed_requests":0,"results":results}
    (a.output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print("ICD_GEO_PILOT_SUMMARY",json.dumps({k:v for k,v in summary.items() if k!="results"}),flush=True)
if __name__=="__main__":main()
