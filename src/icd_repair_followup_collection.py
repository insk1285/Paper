"""Bounded follow-up to repaired baseline searches.

Only WHO label spelling variants are eligible. Conjunction and descriptor
alternatives remain held until semantic/sample precision review. Counts here
are discovery evidence, never compared as verified research-gap denominators.
"""
import collections as C,json
from icd_paper_corpus import hash_text
from icd_repair_collection import digest as repair_digest,records as repair_records
from icd_staged_expansion import baseline_metric,code_gate
from icd_query_evidence import analysis_count

def digest(plan):return hash_text(json.dumps(plan,sort_keys=True,separators=(",",":"),ensure_ascii=False))

def exact_spelling(c):
    from icd_mapping_expansion import text_variants
    from icd_baseline_followup import phrase
    return c["basis"]=="WHO_label_spelling_variant" and not c["scope_flags"] and not c["mapping_validated"] and c["query_base"] in {
        phrase(v["term"],"tiab") for v in text_variants(c["label"]) if v["basis"]=="orthographic_variant_only"}

def build(repair,prior,archive):
    from icd_full_scope import grouped_queries
    rows=[];over=[];used=set(prior)|set(archive);codes=[]
    for c in sorted(repair["codes"],key=lambda c:c["code"]):
        if not exact_spelling(c):continue
        codes.append(c["code"])
        for r in grouped_queries(c,repair["snapshot_date"]):
            if baseline_metric(r) is not None:continue
            h=r["query_sha256"]
            if h in used:
                over.append(h);continue
            used.add(h);rows.append(r|{"kind":"repair_followup_discovery","chapter":c["chapter"]})
    return {"version":1,"repair_plan_sha256":repair_digest(repair),"codes":codes,
            "rows":rows,"overlaps":over,"validated_mapping":False,"validated_novelty":False}

def validate(plan,repair,prior,archive):
    if plan!=build(repair,prior,archive):raise ValueError("repair followup plan differs from exact spelling inventory")

def restore(state,repair,prior,archive):
    keys={"repair_followup_plan","repair_followup_plan_sha256","repair_followup_records"}
    if not keys&set(state):return None
    if not keys<=set(state) or repair is None:raise ValueError("incomplete repair followup state")
    p=state["repair_followup_plan"];validate(p,repair,prior,archive)
    if digest(p)!=state["repair_followup_plan_sha256"]:raise ValueError("repair followup digest changed")
    records(p,state)
    return p

def activate(state,plan):
    if any(k in state for k in ("repair_followup_plan","repair_followup_plan_sha256","repair_followup_records")):raise ValueError("already initialized")
    state["repair_followup_plan"]=plan;state["repair_followup_plan_sha256"]=digest(plan);state["repair_followup_records"]={}
    return plan

def records(plan,state):
    if plan is None:return {}
    rs=state.get("repair_followup_records",{});by={r["query_sha256"]:r for r in plan["rows"]}
    if not isinstance(rs,dict) or not set(rs)<=set(by):raise ValueError("followup result outside plan")
    for h,v in rs.items():
        if v["query_sha256"]!=h or v["code"]!=by[h]["code"] or v["query"]!=by[h]["query"] or v["status"] not in {"ok","query_warning"}:
            raise ValueError("followup result identity mismatch")
    return rs

def eligible(repair,state):
    if repair is None:return set()
    by=C.defaultdict(dict);rs=repair_records(repair,state)
    for r in repair["rows"]:by[r["code"]][r["metric"]]=analysis_count(rs.get(r["query_sha256"]),r["query"])
    return {c for c,v in by.items() if code_gate(v)=="technical_baseline_pass"}

def pending(plan,repair,state):
    if plan is None:return []
    rs=records(plan,state);allowed=eligible(repair,state);by=C.defaultdict(C.deque)
    for r in plan["rows"]:
        if r["code"] in allowed and r["query_sha256"] not in rs:by[r["code"]].append(r)
    out=[]
    while by:
        for code in sorted(list(by)):
            out.append(by[code].popleft())
            if not by[code]:del by[code]
    return out

def summarize(plan,repair,state):
    if plan is None:return {"active":False,"planned_queries":0,"returned":0,"eligible_remaining":0,"held_remaining":0}
    rs=records(plan,state);left=pending(plan,repair,state)
    return {"active":True,"planned_queries":len(plan["rows"]),"codes":len(plan["codes"]),
        "eligible_codes":len(set(plan["codes"])&eligible(repair,state)),"overlap_holds":len(plan["overlaps"]),
        "returned":len(rs),"eligible_remaining":len(left),"held_remaining":len(plan["rows"])-len(rs)-len(left),
        "plan_sha256":digest(plan),"validated_mapping":False,"validated_novelty":False}

def append_index(index,plan,state):
    if plan is None:return
    from icd_paper_corpus import add_checkpoint
    rs=records(plan,state)
    add_checkpoint(index,{r["query_sha256"]:rs[r["query_sha256"]]|{"kind":"repair_followup_discovery","metric":"repair_followup:"+";".join(r["metrics"])}
                          for r in plan["rows"] if r["query_sha256"] in rs})

def archive_hashes(manifest):
    from pathlib import Path
    from icd_mapping_expansion import historical
    return {hash_text(q) for _,q in historical(Path("migration/evidence"),manifest)}

def prior_hashes(tasks,rows,literal,repair,atlas,subtype):
    from icd_subtype_collection import hashes
    return hashes(tasks,rows,literal,repair,atlas)|{r["query_sha256"] for r in subtype["rows"] if subtype} if subtype else hashes(tasks,rows,literal,repair,atlas)
