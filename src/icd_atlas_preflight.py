"""Offline preflight of the actual whole-scope atlas and frozen collection."""
import argparse,json
from pathlib import Path
from icd_checkpoint_collect import make_tasks,digest,restore,check_resume
from icd_staged_expansion import plan_rows,plan_hash,get_state
from icd_literal_collection import freeze as freeze_literal
from icd_repair_collection import freeze as freeze_repair
from icd_atlas_collection import freeze,summarize,activate,queue,pending
from icd_paper_corpus import write

def main():
    p=argparse.ArgumentParser()
    for k in ("atlas","plan","checkpoint","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    root=Path("migration/evidence");tasks=make_tasks(a.plan);h=digest(tasks)
    done=restore(a.checkpoint/"checkpoint.jsonl",tasks,h)
    check_resume(json.loads((a.checkpoint/"summary.json").read_text()),tasks,h,done)
    work=a.checkpoint/"expansion";rows=plan_rows([json.loads(l) for l in (work/"query_reconciliation.jsonl").read_text().splitlines()])
    state=get_state(work/"checkpoint.json",plan_hash(rows,h),rows)
    literal=freeze_literal(root,tasks,done,rows,h)
    repair=freeze_repair(root,tasks,done,rows,literal,h)
    plan=activate(state,freeze(a.atlas,root,tasks,rows,literal,repair,h))
    summary=summarize(plan,state)
    summary["active"]=False;summary["new_pubmed_requests"]=0
    write(a.output/"atlas_collection_plan.json",plan);write(a.output/"summary.json",summary)
    print("ICD_ATLAS_COLLECTION_PREFLIGHT",json.dumps(summary,ensure_ascii=False),flush=True)
if __name__=="__main__":main()
