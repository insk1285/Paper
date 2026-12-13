"""Staged expansion of existing provisional mappings, under the single PubMed collector.

The 882-task checkpoint is immutable. New tasks retain exact query lineage.
A clean count is a technical gate, not clinical mapping validation.
"""
import argparse, collections as C, json, time
from pathlib import Path
from icd_checkpoint_collect import make_tasks, digest, restore, check_resume, fetch, in_window, reconcile as source_reconcile
from icd_mapping_expansion import reconcile as build_reconciliation
from icd_paper_corpus import archive_index, add_checkpoint, ARCHIVE, write, hash_text

BASE_METRICS=("total","2016_2020","2021_2025","2026_ytd")
MAX_REQUESTS=400
MAX_SECONDS=1200

def baseline_metric(row):
    return next((k for k in BASE_METRICS if "precision:"+k in row["metrics"]),None)

def plan_rows(rows):
    keys=[(r["code"],r["query"]) for r in rows]
    if len(keys)!=len(set(keys)):raise ValueError("duplicate expansion queries")
    counts=C.Counter(r["reconciliation_status"] for r in rows)
    if counts!={"no_archived_match":7982,"existing_checkpoint_plan":234,"archive_clean_reuse_review":72}:
        raise ValueError("reconciliation changed; re-review before dispatch")
    return sorted(rows,key=lambda r:(baseline_metric(r) is None,r["code"],r["query"]))

def plan_hash(rows,original_hash):
    return hash_text(json.dumps({"original_plan":original_hash,"rows":rows},sort_keys=True,separators=(",",":"),ensure_ascii=False))

def archive_count(row):
    matches=row["archive_matches"]
    if not matches or not all(x["clean"] for x in matches):return None
    vals={x["count"] for x in matches}
    return next(iter(vals)) if len(vals)==1 else None

def result_count(row,original,records):
    status=row["reconciliation_status"];k=(row["code"],row["query"])
    if status=="existing_checkpoint_plan":
        hit=original.get(k)
    elif status=="archive_clean_reuse_review":
        return archive_count(row)
    elif status=="no_archived_match":
        hit=records.get(row["query_sha256"])
    else:return None
    if hit and hit["status"]=="ok" and type(hit.get("count")) is int and hit["count"]>=0:
        return hit["count"]
    return None

def code_gate(values):
    if any(k not in values or values[k] is None for k in BASE_METRICS):return "baseline_missing_or_warning"
    total,past,recent,ytd=(values[k] for k in BASE_METRICS)
    if min(total,past,recent,ytd)<0 or past+recent+ytd>total:return "baseline_inconsistent"
    if recent==0:return "baseline_recent_zero_review"
    return "technical_baseline_pass"

def gates(rows,original,records):
    by=C.defaultdict(dict)
    for row in rows:
        m=baseline_metric(row)
        if m:by[row["code"]][m]=result_count(row,original,records)
    return {code:code_gate(v) for code,v in by.items()}

def get_state(path,h,rows):
    if not path.exists():return {"plan_sha256":h,"stop":"new","records":{}}
    s=json.loads(path.read_text())
    allowed={r["query_sha256"]:r for r in rows if r["reconciliation_status"]=="no_archived_match"}
    if s["plan_sha256"]!=h or not set(s["records"])<=set(allowed):raise ValueError("expansion checkpoint mismatch")
    for k,r in s["records"].items():
        target=allowed[k]
        if r["code"]!=target["code"] or r["query"]!=target["query"] or r["status"] not in {"ok","query_warning"}:
            raise ValueError("expansion result mismatch")
    if s["stop"] not in {"new","in_flight","source_stop","source_reconciliation_required","outside_ncbi_window","batch_limit","complete_or_review_hold"}:
        raise ValueError("unknown expansion state")
    return s

def execute(rows,original,state,path,scheduled,literal=None,repair=None,atlas=None,subtype=None,followup=None,coverage=None):
    from icd_literal_collection import pending_rows
    from icd_repair_collection import pending as pending_repair
    from icd_atlas_collection import pending as pending_atlas
    from icd_subtype_collection import pending as pending_subtype,queue as subtype_queue
    if scheduled and state["stop"] in {"in_flight","source_stop","source_reconciliation_required"}:
        return 0
    if not in_window():state["stop"]="outside_ncbi_window";write(path,state);return 0
    try:allowed=source_reconcile()
    except (OSError,ValueError,KeyError):allowed=False
    if not allowed:
        state["stop"]="source_reconciliation_required";write(path,state);return 0
    records=state["records"];start=time.monotonic();attempts=0
    candidates=[r for r in rows if r["reconciliation_status"]=="no_archived_match"]
    baseline=[r for r in candidates if baseline_metric(r) and r["query_sha256"] not in records]
    pending=baseline
    extra=[];fix=[];broad=[];typing=[];coverage_pending=[]
    if not pending:
        eligible=gates(rows,original,records)
        pending=[r for r in candidates if not baseline_metric(r) and r["query_sha256"] not in records and eligible.get(r["code"])=="technical_baseline_pass"]
        from icd_balanced_query_order import order_method_bundles
        manifest=json.loads(Path("migration/evidence/48265583773/full-icd-manifest/manifest.json").read_text())
        pending=order_method_bundles(pending,rows,records,{r["code"]:r["chapter"] for r in manifest["rows"]})
        extra=pending_rows(literal,state)
        from icd_repair_followup_collection import pending as pending_followup
        fix=pending_repair(repair,state)+pending_followup(followup,repair,state)
        broad=pending_atlas(atlas,state)
        typing=pending_subtype(subtype,state)
        from icd_coverage_collection import pending as pending_coverage
        coverage_pending=pending_coverage(coverage,state,original)
        broad+=coverage_pending
    first=state.get("in_flight_query_sha256") if not scheduled and state["stop"] in {"in_flight","source_stop","source_reconciliation_required"} else None
    queue=subtype_queue(pending,extra,fix,broad,typing,MAX_REQUESTS,first)
    for kind,row in queue:
        if not in_window():state["stop"]="outside_ncbi_window";break
        if attempts>=MAX_REQUESTS or time.monotonic()-start>=MAX_SECONDS:state["stop"]="batch_limit";break
        if kind=="repair" and row.get("kind")=="repair_followup_discovery":kind="repair_followup"
        if kind=="atlas" and row.get("kind")=="coverage_discovery":kind="coverage"
        state["stop"]="in_flight";state["in_flight_query_sha256"]=row["query_sha256"];state["in_flight_scope"]=kind;write(path,state)
        answer=fetch(row["query"]);attempts+=1
        if answer["status"]=="source_stop":
            state["stop"]="source_stop";state["source_error"]=answer;break
        target=records if kind=="existing" else state["literal_records"] if kind=="literal" else state["repair_records"] if kind=="repair" else state["repair_followup_records"] if kind=="repair_followup" else state["coverage_records"] if kind=="coverage" else state["atlas_records"] if kind=="atlas" else state["subtype_records"]
        target[row["query_sha256"]]={**answer,"code":row["code"],"query":row["query"],"query_sha256":row["query_sha256"]}
        state.pop("in_flight_query_sha256",None);state.pop("in_flight_scope",None);state.pop("source_error",None)
        state["stop"]="batch_limit";write(path,state)
    else:
        state["stop"]="batch_limit" if len(pending)+len(extra)+len(fix)+len(broad)+len(typing)>len(queue) or (pending and baseline) else "complete_or_review_hold"
    if state["stop"]=="complete_or_review_hold" and coverage is not None:
        from icd_coverage_collection import pending as pending_coverage
        if pending_coverage(coverage,state,original):state["stop"]="batch_limit"
    write(path,state)
    return attempts

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--plan",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True);p.add_argument("--live",action="store_true")
    p.add_argument("--scheduled",action="store_true");a=p.parse_args()
    out=a.output;work=out/"expansion";work.mkdir(parents=True,exist_ok=True)
    build_reconciliation(Path("migration/evidence"),work,a.plan)
    rows=plan_rows([json.loads(x) for x in (work/"query_reconciliation.jsonl").read_text().splitlines()])
    original_tasks=make_tasks(a.plan);original_hash=digest(original_tasks)
    h=plan_hash(rows,original_hash);original_summary=json.loads((out/"summary.json").read_text())
    done=restore(out/"checkpoint.jsonl",original_tasks,original_hash)
    if a.live:check_resume(original_summary,original_tasks,original_hash,done)
    elif original_summary["stop"]!="dry_run":raise ValueError("expected offline PR validation")
    original={(r["code"],r["query"]):r for r in done.values()}
    path=work/"checkpoint.json";state=get_state(path,h,rows);attempts=0
    from icd_literal_collection import freeze,activate,restore_plan,summary as literal_summary,append_index
    literal=restore_plan(work,state,original_tasks,rows,original_hash)
    from icd_repair_collection import freeze as freeze_repair,restore as restore_repair,activate as activate_repair,summarize as repair_summary,append_index as append_repair
    repair=restore_repair(state,original_tasks,rows,literal,original_hash)
    from icd_atlas_collection import restore as restore_atlas,freeze as freeze_atlas,activate as activate_atlas,old_hashes,summarize as atlas_summary,append_index as append_atlas,phenotype_evidence
    atlas=restore_atlas(state,original_hash,old_hashes(original_tasks,rows,literal,repair))
    from icd_subtype_collection import restore as restore_subtype,freeze as freeze_subtype,activate as activate_subtype,hashes as subtype_hashes,summarize as subtype_summary,append_index as append_subtype,evidence as subtype_evidence
    subtype=restore_subtype(state,original_hash,subtype_hashes(original_tasks,rows,literal,repair,atlas))
    from icd_repair_followup_collection import restore as restore_followup,activate as activate_followup,build as build_followup,prior_hashes as followup_hashes,archive_hashes as followup_archive,summarize as followup_summary,append_index as append_followup
    manifest=json.loads(Path('migration/evidence/48265583773/full-icd-manifest/manifest.json').read_text())
    archived_followup=followup_archive(manifest) if repair else set()
    followup=restore_followup(state,repair,followup_hashes(original_tasks,rows,literal,repair,atlas,subtype),archived_followup)
    from icd_coverage_collection import restore as restore_coverage,activate as activate_coverage,build as build_coverage,previous_hashes as coverage_hashes,summarize as coverage_summary,append_index as append_coverage
    cprior=coverage_hashes(followup_hashes(original_tasks,rows,literal,repair,atlas,subtype),followup)
    coverage=restore_coverage(state,subtype,rows,manifest,cprior,archived_followup)
    if a.live and original_summary["stop"]=="complete" and original_summary["remaining"]==0:
        # Existing holds remain untouched until explicitly reviewed.
        if literal is None and state["stop"] not in {"in_flight","source_stop","source_reconciliation_required"}:
            literal=activate(work,state,freeze(Path("migration/evidence"),original_tasks,done,rows,original_hash))
            write(path,state)
        if repair is None and literal is not None and state["stop"] not in {"in_flight","source_stop","source_reconciliation_required"}:
            repair=activate_repair(state,freeze_repair(Path("migration/evidence"),original_tasks,done,rows,literal,original_hash))
            write(path,state)
        if atlas is None and literal is not None and repair is not None and state["stop"] not in {"in_flight","source_stop","source_reconciliation_required"} and Path("atlas/summary.json").exists():
            atlas=activate_atlas(state,freeze_atlas(Path("atlas"),Path("migration/evidence"),original_tasks,rows,literal,repair,original_hash))
            write(path,state)
        if subtype is None and atlas is not None and state['stop'] not in {'in_flight','source_stop','source_reconciliation_required'} and Path('subtype-review/summary.json').exists():
            subtype=activate_subtype(state,freeze_subtype(Path('subtype-review'),Path('migration/evidence'),original_tasks,rows,literal,repair,atlas,original_hash))
            write(path,state)
        if followup is None and repair is not None and subtype is not None and state['stop'] not in {'in_flight','source_stop','source_reconciliation_required'}:
            followup=activate_followup(state,build_followup(repair,followup_hashes(original_tasks,rows,literal,repair,atlas,subtype),followup_archive(manifest)))
            write(path,state)
        if coverage is None and subtype is not None and followup is not None and state["stop"] not in {"in_flight","source_stop","source_reconciliation_required"}:
            cprior=coverage_hashes(followup_hashes(original_tasks,rows,literal,repair,atlas,subtype),followup)
            coverage=activate_coverage(state,build_coverage(subtype,rows,manifest,cprior,followup_archive(manifest)))
            write(path,state)
        attempts=execute(rows,original,state,path,a.scheduled,literal,repair,atlas,subtype,followup,coverage)
        stop=state["stop"]
    else:stop="initial_882_incomplete" if a.live else "dry_run"
    status=gates(rows,original,state["records"])
    pending=[r for r in rows if r["reconciliation_status"]=="no_archived_match" and r["query_sha256"] not in state["records"]]
    # Retain paper IDs and exact query links, but do not label them as verified disease evidence.
    index=archive_index(json.loads(ARCHIVE.read_text()))
    add_checkpoint(index,done)
    extra=[r|{"kind":"expansion","metric":";".join(next(x["metrics"] for x in rows if x["query_sha256"]==r["query_sha256"]))} for r in state["records"].values()]
    add_checkpoint(index,{i:r for i,r in enumerate(extra)})
    append_index(index,literal,state)
    append_repair(index,repair,state)
    append_atlas(index,atlas,state)
    append_subtype(index,subtype,state)
    append_followup(index,followup,state)
    append_coverage(index,coverage,state)
    coverage_status=coverage_summary(coverage,state,original)
    write(work/"coverage_summary.json",coverage_status)
    followup_status=followup_summary(followup,repair,state)
    write(work/'repair_followup_summary.json',followup_status)
    subtype_status=subtype_summary(subtype,state)
    write(work/'subtype_summary.json',subtype_status)
    write(work/'subtype_discovery_evidence.json',subtype_evidence(subtype,state))
    atlas_status=atlas_summary(atlas,state)
    write(work/"atlas_summary.json",atlas_status)
    write(work/"subphenotype_evidence.json",phenotype_evidence(atlas,state))
    repair_status=repair_summary(repair,state)
    write(work/"repair_summary.json",repair_status)
    literal_status=literal_summary(literal,state)
    write(work/"literal_summary.json",literal_status)
    write(work/"paper_index.json",list(index.values()))
    summary={"planned_exact_queries":len(rows),"new_query_candidates":7982,"initial_checkpoint_overlap":234,
       "archived_exact_reuse_review":72,"new_baseline_queries":sum(baseline_metric(r) is not None and r["reconciliation_status"]=="no_archived_match" for r in rows),
       "codes":len(status),"technical_baseline_status":dict(C.Counter(status.values())),
       "new_queries_returned":len(state["records"]),"new_queries_clean":sum(r["status"]=="ok" for r in state["records"].values()),
       "remaining_new_queries":len(pending),"remaining_baseline_queries":sum(baseline_metric(r) is not None for r in pending),
       "remaining_method_queries_technical_gate_pass":sum(not baseline_metric(r) and status[r["code"]]=="technical_baseline_pass" for r in pending),
       "unique_pmid_index":len(index),"literal_extension":literal_status,"repair_discovery":repair_status,"atlas_discovery":atlas_status,"subtype_discovery":subtype_status,"repair_followup_discovery":followup_status,"coverage_discovery":coverage_status,"attempts_this_run":attempts,"stop":stop,"plan_sha256":h,
       "validated_mappings":0,"validated_novelty":0}
    write(work/"expansion_summary.json",summary);print("STAGED_EXPANSION_SUMMARY",json.dumps(summary))
    return 2 if stop in {"source_stop","in_flight","source_reconciliation_required"} else 0
if __name__=="__main__":raise SystemExit(main())
