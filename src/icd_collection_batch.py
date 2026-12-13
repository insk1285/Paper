"""Serial, bounded collection batches. No new PubMed client or parallelism."""
import argparse, json, subprocess, sys, time
from pathlib import Path
from icd_checkpoint_collect import in_window
from icd_paper_corpus import write

MAX_ROUNDS=6
# A round may take up to two 20-minute query stages plus a bounded
# EFetch stage and local extraction. Leave 90 minutes for the last
# round, checkpoint upload and overhead in the 300-minute job.
START_DEADLINE_SECONDS=210*60
SOURCE_HOLDS={"source_stop","in_flight","source_reconciliation_required"}
CHAIN_HOLDS={"source_hold","stage_failure","in_flight","checkpoint_regression"}
STAGES=("icd_checkpoint_collect","icd_staged_expansion","icd_paper_corpus")
SUMMARY_FILES=("summary.json","expansion/expansion_summary.json","paper_summary.json")
STATE_FILES=("expansion/checkpoint.json","paper_checkpoint.json")

def read(out,name):
    p=out/name
    return json.loads(p.read_text()) if p.exists() else {}

def snapshots(out):
    return [read(out,n) for n in SUMMARY_FILES]

def hold(out,include_chain=True):
    for n in SUMMARY_FILES+STATE_FILES:
        reason=read(out,n).get("stop")
        if reason in SOURCE_HOLDS:return {"file":n,"reason":reason}
    if include_chain:
        reason=read(out,"batch_chain_summary.json").get("stop")
        if reason in CHAIN_HOLDS:return {"file":"batch_chain_summary.json","reason":reason}
    return None

def counts(out):
    c,e,p=snapshots(out)
    return (c.get("planned",0)-c.get("remaining",0),e.get("new_queries_returned",0),
            p.get("paper_records_enriched",0),p.get("structured_abstract_records",0),p.get("legacy_abstract_backfill_held",0),e.get("literal_extension",{}).get("new_queries_returned",0),e.get("repair_discovery",{}).get("returned",0),e.get("atlas_discovery",{}).get("returned",0),p.get("subtype_abstract_records",0),e.get("subtype_discovery",{}).get("returned",0),e.get("repair_followup_discovery",{}).get("returned",0),e.get("coverage_discovery",{}).get("returned",0))

def finished(out):
    c,e,p=snapshots(out)
    return (c.get("stop")=="complete" and e.get("stop")=="complete_or_review_hold"
        and e.get("remaining_baseline_queries")==0
        and e.get("remaining_method_queries_technical_gate_pass")==0
        and e.get("literal_extension",{}).get("remaining_new_queries",0)==0
        and e.get("repair_discovery",{}).get("remaining",0)==0
        and e.get("atlas_discovery",{}).get("eligible_remaining",0)==0
        and e.get("subtype_discovery",{}).get("remaining",0)==0
        and e.get("repair_followup_discovery",{}).get("eligible_remaining",0)==0
        and e.get("coverage_discovery",{}).get("eligible_remaining",0)==0
        and p.get("stop") in {"complete","complete_or_review_hold"}
        and p.get("paper_records_enriched",0)+p.get("unresolved_pmids",0)==p.get("unique_pmid_index")
        and p.get("legacy_abstract_backfill_pending",0)==0 and p.get("subtype_abstract_backfill_pending",0)==0)

def call_stage(stage,plan,out,scheduled,dry):
    args=[sys.executable,str(Path(__file__).with_name(stage+".py")),"--plan",str(plan),"--output",str(out)]
    if dry and stage==STAGES[0]:args.append("--dry-run")
    if not dry and stage!=STAGES[0]:args.append("--live")
    if scheduled:args.append("--scheduled")
    return subprocess.run(args,check=False).returncode

def rebuild_paper(plan,out):
    args=[sys.executable,str(Path(__file__).with_name("icd_paper_corpus.py")),"--plan",str(plan),"--output",str(out),"--rebuild-only"]
    return subprocess.run(args,check=False).returncode

def run_chain(plan,out,scheduled=False,dry=False,runner=call_stage,window=in_window,clock=time.monotonic,rebuild=rebuild_paper):
    out.mkdir(parents=True,exist_ok=True)
    history=[];start=clock()
    before=counts(out)
    def save(stop,**extra):
        result=dict(stop=stop,rounds_completed=len(history),rounds=history,
            count_responses=counts(out)[0],expansion_responses=counts(out)[1],
            paper_records_enriched=counts(out)[2],structured_abstract_records=counts(out)[3],legacy_abstract_backfill_held=counts(out)[4],literal_responses=counts(out)[5],repair_responses=counts(out)[6],atlas_responses=counts(out)[7],subtype_abstract_records=counts(out)[8],subtype_query_responses=counts(out)[9],repair_followup_responses=counts(out)[10],coverage_responses=counts(out)[11],max_rounds=1 if dry else MAX_ROUNDS,
            new_pubmed_client=False,**extra)
        write(out/"batch_chain_summary.json",result)
        print("ICD_BATCH_CHAIN",json.dumps(result),flush=True)
        return result
    if not dry and scheduled and (h:=hold(out)):
        save("source_hold",hold=h);return 2
    paper_first=False
    if not dry and not scheduled:
        # A manual resume of a paper hold must recover the held paper stage
        # before any new discovery requests. Multiple held stages require review.
        if any(read(out,n).get("stop") in SOURCE_HOLDS for n in (SUMMARY_FILES[2],STATE_FILES[1])):
            for n in (SUMMARY_FILES[0],SUMMARY_FILES[1],STATE_FILES[0]):
                reason=read(out,n).get("stop")
                if reason in SOURCE_HOLDS:
                    save("source_hold",hold={"file":n,"reason":reason},multiple_source_holds=True);return 2
            paper_first=True
    for i in range(1,(1 if dry else MAX_ROUNDS)+1):
        if not dry and not window():
            save("outside_ncbi_window");return 0
        if not dry and i>1 and clock()-start>=START_DEADLINE_SECONDS:
            save("batch_time_limit");return 0
        # A manual first round has already passed the exact prior-run check.
        # Every subsequent round uses the same fail-closed scheduled guards.
        auto=scheduled or i>1
        stages=(STAGES[2],) if paper_first and i==1 else STAGES
        for stage in stages:
            save("in_flight",round=i,stage=stage)
            rc=runner(stage,plan,out,auto,dry)
            if rc:
                extra={}
                # Expansion writes its validated partial summary before returning
                # a source stop. Refresh derived paper outputs without fetching
                # or releasing the source hold. Other failures stay fail-closed.
                if (not dry and stage==STAGES[1] and
                    read(out,SUMMARY_FILES[1]).get("stop")=="source_stop" and
                    (out/"paper_checkpoint.json").is_file()):
                    extra["offline_rebuild_returncode"]=rebuild(plan,out)
                save("stage_failure",round=i,stage=stage,returncode=rc,**extra);return rc
            if not dry:
                # Inspect only the stage just completed (other stages may hold
                # stale summaries during an explicitly reviewed manual resume).
                idx=STAGES.index(stage)
                reason=read(out,SUMMARY_FILES[idx]).get("stop")
                if reason in SOURCE_HOLDS:
                    save("source_hold",round=i,stage=stage,hold={"file":SUMMARY_FILES[idx],"reason":reason});return 2
        after=counts(out)
        if any(a<b for a,b in zip(after,before)):
            save("checkpoint_regression",round=i);return 2
        delta=[a-b for a,b in zip(after,before)]
        history.append({"round":i,"reviewed_paper_recovery_only":paper_first and i==1,"new_count_responses":delta[0],
            "new_expansion_responses":delta[1],"new_paper_records":delta[2],
            "new_structured_abstracts":delta[3],"new_structure_review_holds":delta[4],"new_literal_responses":delta[5],"new_repair_responses":delta[6],"new_atlas_responses":delta[7],"new_subtype_abstracts":delta[8],"new_subtype_queries":delta[9],"new_repair_followup_queries":delta[10],"new_coverage_queries":delta[11]})
        before=after
        if dry:
            save("dry_run");return 0
        if h:=hold(out,include_chain=False):
            save("source_hold",hold=h);return 2
        if finished(out):
            save("complete_or_review_hold");return 0
        if not window():
            save("outside_ncbi_window");return 0
        if not any(delta):
            save("no_progress_review");return 0
        save("round_complete")
    save("batch_limit")
    return 0

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--scheduled",action="store_true")
    p.add_argument("--dry-run",action="store_true")
    a=p.parse_args()
    return run_chain(a.plan,a.output,a.scheduled,a.dry_run)
if __name__=="__main__":raise SystemExit(main())
