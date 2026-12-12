"""Frozen, provisional literal-scope extension under the same serial collector.

This first extension uses only the 130 unflagged disease literals with all
four baseline counts already technically consistent. No warned query retry.
Keep this pool separate from the mapped 224-code comparison pool.
"""
import collections as C
import json
from pathlib import Path
from icd_paper_corpus import hash_text,write

POOL_SIZE=130
PLAN_SIZE=4810
NEW_SIZE=4290
BASE_SIZE=520
RESERVED_REQUESTS=80
CLEAN={"archive_exact_clean","current_exact_clean"}

def freeze(root,tasks,done,base_rows,original_hash):
    # The initial 882 responses are immutable. The existing 224-code expansion
    # is disjoint from the literal pool, so its changing responses cannot alter
    # extension membership or the plan digest.
    from icd_offline_batch import inputs
    from icd_mapping_expansion import historical
    from icd_evidence_readout import scope_plan
    from icd_full_scope_reuse import build_scope_review
    from icd_literal_scope_plan import build_plan
    if len(done)!=882:raise ValueError("literal extension requires completed initial checkpoint")
    manifest,counts,_,queue=inputs(root)
    coverage=[{"code":r["code"],"sampled_pmids":0,"enriched_pmids":0} for r in manifest["rows"]]
    packets,drafts=scope_plan(root,manifest,counts,queue,tasks,done,base_rows,coverage)
    scope=build_scope_review(packets,drafts,done,base_rows,{})
    reviewed=build_plan(manifest,scope,packets,historical(root,manifest),tasks,done,base_rows,{})
    codes=[r for r in reviewed["codes"] if r["status"]=="provisional_literal_technical_pass"]
    rows=reviewed["literal_query_plan"]
    plan={"version":1,"original_plan_sha256":original_hash,
          "scope_basis":"WHO_label_literal_tiab","snapshot_date":manifest["snapshot_date"],
          "codes":[{"code":r["code"],"chapter":r["chapter"],"label":r["label"],"literal_query_base":r["literal_query_base"]} for r in sorted(codes,key=lambda r:r["code"])],
          "rows":rows,"mapping_validated":False,"scientific_novelty_validated":False}
    validate(plan,tasks,base_rows,original_hash)
    return plan

def validate(plan,tasks,base_rows,original_hash):
    from icd_full_scope import grouped_queries
    from icd_staged_expansion import baseline_metric,code_gate
    if plan["version"]!=1 or plan["original_plan_sha256"]!=original_hash or plan["mapping_validated"] or plan["scientific_novelty_validated"]:
        raise ValueError("literal plan identity mismatch")
    codes={r["code"]:r for r in plan["codes"]};rows=plan["rows"]
    if len(codes)!=POOL_SIZE or len(plan["codes"])!=POOL_SIZE or len(rows)!=PLAN_SIZE or set(codes)&{r["code"] for r in base_rows}:
        raise ValueError("literal pool inventory changed")
    expected={}
    for code,r in codes.items():
        for q in grouped_queries({"code":code,"query_base":r["literal_query_base"]},plan["snapshot_date"]):
            expected[(code,q["query_sha256"])]=q
    old_hashes={hash_text(r["query"]) for r in tasks}|{r["query_sha256"] for r in base_rows}
    seen=set();new=set();baseline=C.defaultdict(dict)
    for row in rows:
        h=row["query_sha256"];k=(row["code"],h)
        if k in seen or h!=hash_text(row["query"]) or k not in expected:raise ValueError("literal query identity mismatch")
        seen.add(k)
        if row["query"]!=expected[k]["query"] or row["metrics"]!=expected[k]["metrics"] or row["validated_mapping"] or row["dispatch_authorized"]:
            raise ValueError("literal query semantics changed")
        m=baseline_metric(row)
        if m:
            if row["evidence_status"] not in CLEAN or type(row["count"]) is not int or row["count"]<0:
                raise ValueError("literal baseline evidence mismatch")
            baseline[row["code"]][m]=row["count"]
        else:
            if row["evidence_status"]!="new_exact_query" or row["count"] is not None or h in old_hashes or h in new:
                raise ValueError("literal method overlap or prior response; hold for review")
            new.add(h)
    if seen!=set(expected) or len(new)!=NEW_SIZE or len(baseline)!=POOL_SIZE or any(code_gate(v)!="technical_baseline_pass" for v in baseline.values()):
        raise ValueError("literal baseline or query inventory changed")

def plan_digest(plan):
    return hash_text(json.dumps(plan,sort_keys=True,separators=(",",":"),ensure_ascii=False))

def state_records(plan,state):
    records=state.get("literal_records",{})
    if not isinstance(records,dict):raise ValueError("invalid literal checkpoint")
    allowed={r["query_sha256"]:r for r in plan["rows"] if r["evidence_status"]=="new_exact_query"}
    if not set(records)<=set(allowed):raise ValueError("literal checkpoint outside plan")
    for h,r in records.items():
        target=allowed[h]
        if r["code"]!=target["code"] or r["query"]!=target["query"] or r["query_sha256"]!=h or r["status"] not in {"ok","query_warning"}:
            raise ValueError("literal result identity mismatch")
    return records

def activate(work,state,plan):
    path=work/"literal_plan.json";h=plan_digest(plan)
    if path.exists() or "literal_plan_sha256" in state or "literal_records" in state:
        if not path.exists() or state.get("literal_plan_sha256")!=h or plan_digest(json.loads(path.read_text()))!=h:
            raise ValueError("literal plan/checkpoint mismatch")
        state_records(plan,state)
    else:
        write(path,plan)
        state["literal_plan_sha256"]=h;state["literal_records"]={}
    return plan

def restore_plan(work,state,tasks,base_rows,original_hash):
    path=work/"literal_plan.json"
    if not path.exists() and "literal_plan_sha256" not in state and "literal_records" not in state:
        return None
    if not path.exists() or not state.get("literal_plan_sha256") or "literal_records" not in state:
        raise ValueError("literal checkpoint incomplete")
    plan=json.loads(path.read_text())
    validate(plan,tasks,base_rows,original_hash)
    if state["literal_plan_sha256"]!=plan_digest(plan):raise ValueError("literal checkpoint digest mismatch")
    state_records(plan,state)
    return plan

def pending_rows(plan,state):
    if plan is None:return []
    from icd_balanced_query_order import order_method_bundles
    records=state_records(plan,state)
    pending=[r for r in plan["rows"] if r["evidence_status"]=="new_exact_query" and r["query_sha256"] not in records]
    return order_method_bundles(pending,plan["rows"],records,{r["code"]:r["chapter"] for r in plan["codes"]})

def shared_queue(existing,literal,budget=400,first=None):
    # Use a fixed 80/320 reservation, transfer spare capacity in either
    # direction, retain a reviewed in-flight query first on manual resume.
    if budget<1:raise ValueError("invalid shared request budget")
    old=list(existing);new=list(literal);out=[]
    if first:
        for pool,kind in ((old,"existing"),(new,"literal")):
            for i,r in enumerate(pool):
                if r["query_sha256"]==first:
                    out.append((kind,pool.pop(i)));break
            if out:break
        if not out:raise ValueError("reviewed in-flight query no longer pending")
    remain=budget-len(out)
    lit_first=sum(k=="literal" for k,_ in out)
    reserve=min(len(new),remain,max(0,RESERVED_REQUESTS-lit_first))
    old_take=min(len(old),remain-reserve)
    new_take=min(len(new),remain-old_take)
    out.extend(("existing",r) for r in old[:old_take])
    out.extend(("literal",r) for r in new[:new_take])
    if len(out)>budget or len({r["query_sha256"] for _,r in out})!=len(out):
        raise ValueError("shared request budget or duplicate query")
    return out

def summary(plan,state):
    if plan is None:
        return {"active":False,"codes":0,"planned_exact_queries":0,"baseline_reused":0,"new_queries_planned":0,
                "new_queries_returned":0,"new_queries_clean":0,"remaining_new_queries":0}
    rs=state_records(plan,state)
    return {"active":True,"codes":len(plan["codes"]),"planned_exact_queries":len(plan["rows"]),
            "baseline_reused":BASE_SIZE,"new_queries_planned":NEW_SIZE,
            "new_queries_returned":len(rs),"new_queries_clean":sum(r["status"]=="ok" for r in rs.values()),
            "remaining_new_queries":NEW_SIZE-len(rs),"plan_sha256":plan_digest(plan),
            "validated_mappings":0,"validated_novelty":0}

def append_index(index,plan,state):
    if plan is None:return
    from icd_paper_corpus import add_checkpoint
    metrics={r["query_sha256"]:";".join(r["metrics"]) for r in plan["rows"]}
    add_checkpoint(index,{h:r|{"kind":"literal_extension","metric":metrics[h]} for h,r in state_records(plan,state).items()})

def analyze_pool(plan,state,labels,allow_zero=True):
    from icd_precision_gap_live import analyze,METRICS
    from icd_research_intelligence import analyze_questions
    from icd_question_counts import QUESTIONS
    from icd_query_evidence import classify
    if plan is None:
        return {"summary":{"codes":0,"comparisons":0,"candidate_gaps":0},"comparisons":[],"candidate_gaps":[]},{"summary":{"codes":0,"comparisons":0,"candidate_gaps":0},"comparisons":[],"candidate_gaps":[]}
    precision=C.defaultdict(dict);questions=C.defaultdict(dict);records=state_records(plan,state)
    for r in plan["rows"]:
        result=records.get(r["query_sha256"])
        quality,v=("pinned_clean_baseline",r["count"]) if r["evidence_status"] in CLEAN else classify(result,r["query"],allow_zero)
        for alias in r["metrics"]:
            family,m=alias.split(":",1)
            dest=precision if family=="precision" else questions
            if m in dest[r["code"]]:raise ValueError("duplicate literal metric")
            dest[r["code"]][m]={"count":v,"status":"ok" if v is not None else "missing_or_warning",
                "query_sha256":r["query_sha256"],"source":r["evidence_status"],"scope_basis":"WHO_label_literal_tiab","count_evidence_status":quality}
    expected={"recent_total"}|set(QUESTIONS)|{f"{q}_component_{i}" for q,terms in QUESTIONS.items() for i in range(1,len(terms)+1)}
    if len(precision)!=POOL_SIZE or set(precision)!=set(questions) or any(set(v)!=set(METRICS) for v in precision.values()) or any(set(v)!=expected for v in questions.values()):
        raise ValueError("literal metric inventory mismatch")
    t=analyze(precision,labels);q=analyze_questions(questions,precision,labels)
    for report in (t,q):
        report["summary"]["scope_basis"]="WHO_label_literal_tiab"
        for row in report["comparisons"]:row["comparison_scope"]="literal_only"
    return t,q

def combine(mapped,literal):
    # Merge output rows only. Never use the pools as each other's peers.
    if {r["code"] for r in mapped["comparisons"]}&{r["code"] for r in literal["comparisons"]}:
        raise ValueError("overlapping comparison pools")
    return {"comparisons":[r|{"comparison_scope":r.get("comparison_scope","mapped_provisional")} for r in mapped["comparisons"]]+literal["comparisons"],
            "candidate_gaps":mapped["candidate_gaps"]+literal["candidate_gaps"]}
