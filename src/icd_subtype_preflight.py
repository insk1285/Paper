"""Preflight real source artifact with isolated simulated responses only."""
import argparse,json,tempfile
from pathlib import Path
from unittest.mock import patch
from icd_checkpoint_collect import make_tasks,digest,restore,check_resume
import icd_staged_expansion as expansion
from icd_literal_collection import restore_plan
from icd_repair_collection import restore as restore_repair
from icd_atlas_collection import restore as restore_atlas,old_hashes
from icd_subtype_collection import freeze,activate,restore as restore_subtype,hashes,queue,pending,summarize,append_index,evidence
from icd_paper_corpus import write,load_state,hash_text

def main():
    p=argparse.ArgumentParser()
    for k in ("review","plan","checkpoint","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    tasks=make_tasks(a.plan);h=digest(tasks);done=restore(a.checkpoint/"checkpoint.jsonl",tasks,h)
    check_resume(json.loads((a.checkpoint/"summary.json").read_text()),tasks,h,done)
    work=a.checkpoint/"expansion"
    rows=expansion.plan_rows([json.loads(l) for l in (work/"query_reconciliation.jsonl").read_text().splitlines()])
    eh=expansion.plan_hash(rows,h);state=expansion.get_state(work/"checkpoint.json",eh,rows)
    literal=restore_plan(work,state,tasks,rows,h);repair=restore_repair(state,tasks,rows,literal,h)
    atlas=restore_atlas(state,h,old_hashes(tasks,rows,literal,repair))
    assert literal and repair and atlas
    plan=activate(state,freeze(a.review,Path("migration/evidence"),tasks,rows,literal,repair,atlas,h))
    prior=hashes(tasks,rows,literal,repair,atlas)
    assert restore_subtype(state,h,prior)==plan
    result=summarize(plan,state)|{"active":False,"new_pubmed_requests":0}
    assert result["planned_queries"]>0 and result["returned"]==0
    # Mock eight successful responses in a separate temp state, never in
    # production artifacts. Prove actual collector routing and corpus append.
    original={(r["code"],r["query"]):r for r in done.values()}
    def fake(q):
        return {"status":"ok","count":1,"sample_pmids":["999999999"],"sample_complete":True,
                "response_sha256":"a"*64,"warnings":{},"query_errors":{},"query_translation":q}
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/"checkpoint.json";write(path,state)
        with patch.object(expansion,"in_window",return_value=True),patch.object(expansion,"source_reconcile",return_value=True),patch.object(expansion,"fetch",side_effect=fake) as f,patch.object(expansion,"MAX_REQUESTS",8):
            assert expansion.execute(rows,original,state,path,False,literal,repair,atlas,plan)==8
            assert f.call_count==8
        reread=expansion.get_state(path,eh,rows);p=restore_subtype(reread,h,prior)
        assert summarize(p,reread)["returned"]==8
        idx={r["pmid"]:r for r in json.loads((a.checkpoint/"paper_index.json").read_text())}
        append_index(idx,p,reread)
        assert idx["999999999"]["links"] and all(r["kind"]=="molecular_subtype_discovery" for r in idx["999999999"]["links"])
        assert evidence(p,reread)["summary"]["validated_subtype_assignments"]==0
        assert len(load_state(a.checkpoint/"paper_checkpoint.json",hash_text(h+":"+eh),idx)["records"])>0
    result["simulated_routing_test_queries"]=8
    write(a.output/"subtype_collection_plan.json",plan);write(a.output/"summary.json",result)
    print("ICD_SUBTYPE_COLLECTION_PREFLIGHT",json.dumps(result,sort_keys=True),flush=True)
if __name__=="__main__":main()
