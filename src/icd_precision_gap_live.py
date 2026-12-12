"""Reproducible, offline research-volume screening of actual ICD collection results.

Compare the 18-code precision pilot separately from the expanding 224-code
provisional mapping pool. Counts and keyword rates are not scientific novelty.
"""
import argparse, collections as C, json, math, statistics
from pathlib import Path
from icd_checkpoint_collect import make_tasks, digest, restore, check_resume
from icd_staged_expansion import plan_rows, plan_hash, get_state, result_count
from icd_paper_corpus import write, hash_text
from icd_query_evidence import classify,plan_count

BASE=("total","2016_2020","2021_2025","2026_ytd","tech_clinical_trial")
TECH=("gwas","mr","transcriptomics","proteomics","metabolomics","single_cell","spatial","multiomics")
METRICS=BASE+tuple("tech_"+t for t in TECH)
CALIPERS=(math.log(2),)*3+(math.log(3),)

def usable(row):
    if not row or row["status"]!="ok":return None
    n=row.get("count")
    return n if type(n) is int and n>=0 else None

def metric(data,c,m):return usable(data[c].get(m))

def features(data,c):
    v=[metric(data,c,m) for m in BASE]
    if None in v:return None
    total,past,recent,ytd,trial=v
    if min(total,past,recent)<=0 or past+recent+ytd>total or trial>recent:return None
    return (math.log(total),math.log(recent),math.log(recent/past),math.log1p(1000*trial/recent))

def evaluate(data,c,t,peers):
    if len(peers)<3:return dict(status="insufficient_peers",peers=peers,expected=None,ratio=None)
    recent=metric(data,c,"2021_2025")
    rates=[metric(data,p,"tech_"+t)/metric(data,p,"2021_2025") for p in peers]
    expected=recent*statistics.median(rates)
    ratio=metric(data,c,"tech_"+t)/expected if expected else None
    gap=expected>=10 and ratio is not None and ratio<=.25 and sum(x>0 for x in rates)>=3
    return dict(status="candidate_gap" if gap else "no_screening_gap",peers=peers,
        expected=round(expected,3),ratio=round(ratio,5) if ratio is not None else None)

def analyze(data,labels):
    eligible={c:f for c in sorted(data) if (f:=features(data,c)) is not None}
    results=[]
    for c in sorted(data):
        for t in TECH:
            m="tech_"+t;v=metric(data,c,m);den=metric(data,c,"2021_2025")
            row=dict(code=c,label=labels[c]["label"],chapter=labels[c]["chapter"],technology=t,
                observed=v,recent_total=den,metric_source=data[c].get(m),
                denominator_source=data[c].get("2021_2025"),validated_novelty=False)
            if c not in eligible or v is None or den is None or v>den:
                results.append(row|{"status":"hold_warning_or_denominator"});continue
            candidates=[]
            for p,feat in eligible.items():
                pn=metric(data,p,m)
                if p==c or pn is None or pn>metric(data,p,"2021_2025"):continue
                ds=[abs(x-y) for x,y in zip(eligible[c],feat)]
                if all(x<=limit for x,limit in zip(ds,CALIPERS)):
                    distance=math.sqrt(sum((x/l)**2 for x,l in zip(ds,CALIPERS))/4)
                    candidates.append((distance,p))
            ordered=[p for _,p in sorted(candidates)]
            peers=ordered[:10]
            same=[p for p in ordered if labels[p]["chapter"]==labels[c]["chapter"]][:10]
            out=evaluate(data,c,t,peers)
            row.update(rate_per_1000=round(v/den*1000,4),**out)
            if out["status"]=="candidate_gap":
                # Select within the entire eligible chapter, not just the global top ten.
                row["same_chapter"]=evaluate(data,c,t,same)
                row["same_chapter_leave_one_out_all_supported"]=(
                    row["same_chapter"]["status"]=="candidate_gap" and
                    all(evaluate(data,c,t,[p for p in same if p!=q])["status"]=="candidate_gap" for q in same))
                row["leave_one_out_all_supported"]=all(evaluate(data,c,t,[p for p in peers if p!=q])["status"]=="candidate_gap" for q in peers)
            results.append(row)
    gaps=sorted([r for r in results if r["status"]=="candidate_gap"],key=lambda r:(r["ratio"],r["code"],r["technology"]))
    summary=dict(codes=len(data),eligible_codes=len(eligible),technology_comparisons=len(results),
        status_counts=dict(C.Counter(r["status"] for r in results)),
        candidate_gaps=len(gaps),leave_one_out_supported=sum(r["leave_one_out_all_supported"] for r in gaps),
        same_chapter_supported=sum(r["same_chapter"]["status"]=="candidate_gap" for r in gaps),
        validated_novelty=0,validated_mappings=0)
    return {"summary":summary,"candidate_gaps":gaps,"comparisons":results}

def initial_data(tasks,done,allow_zero=True):
    data=C.defaultdict(dict)
    for t in tasks:
        if t["kind"]!="precision":continue
        if t["metric"] not in METRICS:raise ValueError("unexpected precision metric")
        k=(t["kind"],t["code"],t["metric"],t["query"]);r=done.get(k)
        if t["metric"] in data[t["code"]]:raise ValueError("duplicate precision metric")
        quality,value=classify(r,t["query"],allow_zero)
        data[t["code"]][t["metric"]]=dict(count=value,
            status="ok" if value is not None else "missing_or_warning",source="initial_checkpoint",count_evidence_status=quality,
            query_sha256=hash_text(t["query"]),response_sha256=r.get("response_sha256") if r else None)
    if len(data)!=18 or any(set(x)!=set(METRICS) for x in data.values()):raise ValueError("precision inventory changed")
    return data

def expansion_data(rows,original,records,allow_zero=True):
    data=C.defaultdict(dict)
    for row in rows:
        for alias in row["metrics"]:
            if not alias.startswith("precision:"):continue
            m=alias.split(":",1)[1]
            if m not in METRICS:continue
            c=row["code"]
            if m in data[c]:raise ValueError("duplicate expanded precision metric")
            value,quality=plan_count(row,original,records,allow_zero)
            data[c][m]=dict(count=value,status="ok" if value is not None else "missing_or_warning",
                source=row["reconciliation_status"],query_sha256=row["query_sha256"],count_evidence_status=quality)
    if len(data)!=224 or any(set(x)!=set(METRICS) for x in data.values()):raise ValueError("expanded precision inventory changed")
    return data

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan",type=Path,required=True);p.add_argument("--checkpoint",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True);p.add_argument("--source-run",type=int,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    tasks=make_tasks(a.plan);h=digest(tasks)
    summary=json.loads((a.checkpoint/"summary.json").read_text())
    done=restore(a.checkpoint/"checkpoint.jsonl",tasks,h);check_resume(summary,tasks,h,done)
    labels={r["code"]:r for r in json.loads(Path("migration/evidence/48265583773/full-icd-manifest/manifest.json").read_text())["rows"]}
    pilot=analyze(initial_data(tasks,done),labels)
    pilot["source"]={"run":a.source_run,"plan_sha256":h,"phase":"initial_precision","snapshot_date":"2026-12-09"}
    write(a.output/"precision_pilot_review.json",pilot)
    # Expansion uses the exact frozen query plan and the same provisional metric definitions.
    work=a.checkpoint/"expansion"
    expanded=None
    if (work/"query_reconciliation.jsonl").exists():
        rows=plan_rows([json.loads(l) for l in (work/"query_reconciliation.jsonl").read_text().splitlines()])
        eh=plan_hash(rows,h)
        es=json.loads((work/"expansion_summary.json").read_text())
        if es["plan_sha256"]!=eh:raise ValueError("expansion summary mismatch")
        state=get_state(work/"checkpoint.json",eh,rows)
        if len(state["records"])!=es["new_queries_returned"]:raise ValueError("expansion checkpoint mismatch")
        original={(r["code"],r["query"]):r for r in done.values()}
        expanded=analyze(expansion_data(rows,original,state["records"]),labels)
        expanded["source"]={"run":a.source_run,"plan_sha256":eh,"phase":"expanded_precision","snapshot_date":"2026-12-09"}
        write(a.output/"expanded_precision_review.json",expanded)
    if a.source_run==48928676744:
        # Reproduce the observed 18-code result, not a generic fixed result for future runs.
        strict_pilot=analyze(initial_data(tasks,done,allow_zero=False),labels)
        assert strict_pilot["summary"]["status_counts"]=={"no_screening_gap":116,"insufficient_peers":8,"candidate_gap":17,"hold_warning_or_denominator":3}
        assert strict_pilot["summary"]["leave_one_out_supported"]==11
    out={"source_run":a.source_run,"source_count_stop":summary["stop"],"pilot":pilot["summary"],
         "expanded":expanded["summary"] if expanded else None,"new_pubmed_requests":0,"validated_novelty":0}
    write(a.output/"summary.json",out)
    print("PRECISION_RESEARCH_GAP_SUMMARY",json.dumps(out))
    print("PRECISION_PILOT_CANDIDATES",json.dumps([{k:r[k] for k in ("code","technology","observed","expected","ratio","leave_one_out_all_supported")} for r in pilot["candidate_gaps"]]))
if __name__=="__main__":main()
