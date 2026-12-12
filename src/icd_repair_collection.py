"""Bounded alternative baseline discovery under the existing serial collector.

A complete four-period search is only a technical discovery result. No
alternative automatically becomes a clinically validated mapping or a
method-comparison denominator. All follow-up methods remain held.
"""
import collections as C
import json
from icd_paper_corpus import hash_text
from icd_precision_screen import queries
from icd_staged_expansion import BASE_METRICS,code_gate
from icd_literal_collection import shared_queue

BASE_RANK={"WHO_label_spelling_variant":0,"archived_unique_descriptor_anchor":1,"all_literal_tokens_conjunction":2}
RESERVED_REQUESTS=40

def digest(plan):
    return hash_text(json.dumps(plan,sort_keys=True,separators=(",",":"),ensure_ascii=False))

def build_plan(review,manifest,original_hash,existing_hashes,archive_hashes):
    by={r["query_sha256"]:r for r in review["alternative_baseline_queries"]}
    used=set(existing_hashes)|set(archive_hashes)
    codes=[];rows=[]
    for packet in sorted(review["repair_packets"],key=lambda r:r["code"]):
        if packet["prior_status"]!="baseline_repair_or_discovery" or packet["scope_flags"]:
            continue
        variants=sorted((a for a in packet["alternatives"] if a["all_four_queries_new"] and a["basis"] in BASE_RANK),
            key=lambda a:(BASE_RANK[a["basis"]],a["query_base"]))
        for a in variants:
            q={m:s for m,s in queries(a,manifest["snapshot_date"]).items() if m in BASE_METRICS}
            hashes=[hash_text(q[m]) for m in BASE_METRICS]
            if set(hashes)!=set(a["query_hashes"]) or any(h in used for h in hashes):continue
            if any(by[h]["code"]!=packet["code"] or by[h]["evidence_status"]!="new_review_only" or by[h]["query"]!=q[m] or by[h]["metric"]!=m for m,h in zip(BASE_METRICS,hashes)):
                raise ValueError("repair alternative lineage mismatch")
            codes.append({"code":packet["code"],"label":packet["label"],"chapter":packet["chapter"],
                "query_base":a["query_base"],"basis":a["basis"],"source":a["source"],
                "scope_flags":[],"mapping_validated":False,
                "purpose":"provisional_baseline_discovery_only"})
            rows.extend({"code":packet["code"],"query":q[m],"metric":m,"query_sha256":h} for m,h in zip(BASE_METRICS,hashes))
            used.update(hashes)
            break
    return {"version":1,"original_plan_sha256":original_hash,"snapshot_date":manifest["snapshot_date"],
        "manifest_sha256":manifest["source_sha256"],"codes":codes,"rows":rows,
        "mapping_validated":False,"method_dispatch_authorized":False}

def freeze(root,tasks,done,base_rows,literal,original_hash):
    from icd_offline_batch import inputs
    from icd_mapping_expansion import historical
    from icd_evidence_readout import scope_plan
    from icd_full_scope_reuse import build_scope_review
    from icd_literal_scope_plan import build_plan as literal_plan
    from icd_scope_repair_review import run as repair_review
    if len(done)!=882 or literal is None:raise ValueError("repair plan requires complete original and literal inventory")
    m,counts,_,queue=inputs(root)
    coverage=[{"code":r["code"],"sampled_pmids":0,"enriched_pmids":0} for r in m["rows"]]
    packets,drafts=scope_plan(root,m,counts,queue,tasks,done,base_rows,coverage)
    scope=build_scope_review(packets,drafts,done,base_rows,{})
    history=historical(root,m)
    reviewed=literal_plan(m,scope,packets,history,tasks,done,base_rows,{})
    repair=repair_review(root,m,scope,reviewed,tasks,done,base_rows,literal,{},{})
    existing={hash_text(r["query"]) for r in tasks}|{r["query_sha256"] for r in base_rows+literal["rows"]}
    plan=build_plan(repair,m,original_hash,existing,{hash_text(q) for _,q in history})
    validate(plan,tasks,base_rows,literal,original_hash)
    return plan

def validate(plan,tasks,base_rows,literal,original_hash):
    if plan["version"]!=1 or plan["original_plan_sha256"]!=original_hash or plan["mapping_validated"] or plan["method_dispatch_authorized"] or literal is None:
        raise ValueError("repair plan identity mismatch")
    codes={r["code"]:r for r in plan["codes"]}
    if len(codes)!=len(plan["codes"]) or len(codes)>62 or not codes:
        raise ValueError("repair code inventory mismatch")
    if set(codes)&({r["code"] for r in base_rows}|{r["code"] for r in literal["codes"]}):
        raise ValueError("repair code overlap")
    existing={hash_text(r["query"]) for r in tasks}|{r["query_sha256"] for r in base_rows+literal["rows"]}
    expected={}
    for code,r in codes.items():
        if r["scope_flags"] or r["mapping_validated"] or r["basis"] not in BASE_RANK:
            raise ValueError("unreviewed repair scope")
        for m,q in queries(r,plan["snapshot_date"]).items():
            if m not in BASE_METRICS:continue
            h=hash_text(q)
            if h in existing or h in expected:raise ValueError("repair query overlap")
            expected[h]={"code":code,"query":q,"metric":m,"query_sha256":h}
    rows={r["query_sha256"]:r for r in plan["rows"]}
    if len(rows)!=len(plan["rows"]) or rows!=expected:raise ValueError("repair query inventory mismatch")

def records(plan,state):
    if plan is None:return {}
    r=state.get("repair_records",{})
    allowed={x["query_sha256"]:x for x in plan["rows"]}
    if not isinstance(r,dict) or not set(r)<=set(allowed):raise ValueError("repair record outside plan")
    for h,x in r.items():
        t=allowed[h]
        if x["query_sha256"]!=h or x["code"]!=t["code"] or x["query"]!=t["query"] or x["status"] not in {"ok","query_warning"}:
            raise ValueError("repair result identity mismatch")
    return r

def restore(state,tasks,base_rows,literal,original_hash):
    keys={"repair_plan","repair_plan_sha256","repair_records"}
    if not keys&set(state):return None
    if not keys<=set(state):raise ValueError("incomplete repair checkpoint")
    p=state["repair_plan"]
    validate(p,tasks,base_rows,literal,original_hash)
    if state["repair_plan_sha256"]!=digest(p):raise ValueError("repair plan digest mismatch")
    records(p,state)
    return p

def activate(state,plan):
    if any(k in state for k in ("repair_plan","repair_plan_sha256","repair_records")):
        raise ValueError("repair plan already initialized")
    state["repair_plan"]=plan;state["repair_plan_sha256"]=digest(plan);state["repair_records"]={}
    return plan

def pending(plan,state):
    if plan is None:return []
    rs=records(plan,state)
    # Resume any partially completed code family before starting new families.
    complete=C.Counter(r["code"] for r in rs.values())
    chapters={r["code"]:r["chapter"] for r in plan["codes"]}
    by=C.defaultdict(list)
    for r in plan["rows"]:
        if r["query_sha256"] not in rs:by[r["code"]].append(r)
    out=[]
    for c in sorted((c for c in by if complete[c]),key=lambda c:(-complete[c],c)):
        out.extend(by.pop(c))
    ch=C.defaultdict(C.deque)
    for c in sorted(by):ch[chapters[c]].append(c)
    while ch:
        for key in sorted(list(ch)):
            out.extend(by[ch[key].popleft()])
            if not ch[key]:del ch[key]
    return out

def queue(existing,literal,repair,budget=400,first=None):
    # Reserve 40 for repair and 80 for literal, within the same 400 calls.
    # The old two-pool scheduler is retained when no repair work is present.
    old=list(existing);lit=list(literal);fix=list(repair);prefix=[]
    if first:
        for kind,pool in (("existing",old),("literal",lit),("repair",fix)):
            for i,r in enumerate(pool):
                if r["query_sha256"]==first:
                    prefix=[(kind,pool.pop(i))];break
            if prefix:break
        if not prefix:raise ValueError("reviewed in-flight query no longer pending")
    remain=budget-len(prefix)
    if remain<0:raise ValueError("invalid repair budget")
    reserve=min(len(fix),remain,max(0,RESERVED_REQUESTS-sum(k=="repair" for k,_ in prefix)))
    # Transfer capacity from repair to existing/literal and back when exhausted.
    core_budget=remain-reserve
    core=shared_queue(old,lit,core_budget) if core_budget else []
    fix_n=min(len(fix),remain-len(core))
    out=prefix+core+[("repair",r) for r in fix[:fix_n]]
    if len(out)>budget or len({r["query_sha256"] for _,r in out})!=len(out):
        raise ValueError("repair shared budget or query overlap")
    return out

def summarize(plan,state):
    if plan is None:return {"active":False,"codes":0,"planned_queries":0,"returned":0,"clean":0,"remaining":0,"technical_pass_codes":0,"method_dispatch_authorized":0}
    rs=records(plan,state)
    by=C.defaultdict(dict)
    for r in plan["rows"]:
        hit=rs.get(r["query_sha256"])
        v=hit.get("count") if hit and hit["status"]=="ok" else None
        by[r["code"]][r["metric"]]=v if type(v) is int and v>=0 else None
    status={code:code_gate(vals) for code,vals in by.items()}
    return {"active":True,"codes":len(plan["codes"]),"planned_queries":len(plan["rows"]),
        "returned":len(rs),"clean":sum(r["status"]=="ok" for r in rs.values()),"remaining":len(plan["rows"])-len(rs),
        "technical_pass_codes":sum(v=="technical_baseline_pass" for v in status.values()),
        "baseline_status_counts":dict(C.Counter(status.values())),"plan_sha256":digest(plan),
        "validated_mappings":0,"method_dispatch_authorized":0}

def append_index(index,plan,state):
    if plan is None:return
    from icd_paper_corpus import add_checkpoint
    metrics={r["query_sha256"]:r["metric"] for r in plan["rows"]}
    add_checkpoint(index,{h:r|{"kind":"repair_discovery","metric":"repair_baseline:"+metrics[h]} for h,r in records(plan,state).items()})

def followup(plan,state,existing_hashes,archive_hashes,index,papers):
    """Generate held precision families only after clean baseline responses."""
    from icd_full_scope import grouped_queries
    from icd_staged_expansion import baseline_metric
    from icd_query_evidence import analysis_count
    if plan is None:return {"summary":{"technical_pass_codes":0,"held_followup_queries":0,"codes_with_abstracts":0,"dispatch_authorized":0},"codes":[],"queries":[]}
    rs=records(plan,state);by=C.defaultdict(dict)
    for r in plan["rows"]:
        hit=rs.get(r["query_sha256"])
        v=analysis_count(hit,r["query"])
        by[r["code"]][r["metric"]]=v if type(v) is int and v>=0 else None
    used=set(existing_hashes)|set(archive_hashes)|{r["query_sha256"] for r in plan["rows"]}
    ids=C.defaultdict(set)
    for pmid,p in index.items():
        for l in p["links"]:
            if l.get("kind")=="repair_discovery":ids[l["code"]].add(pmid)
    rows=[];codes=[]
    for c in plan["codes"]:
        code=c["code"]
        if code_gate(by[code])!="technical_baseline_pass":continue
        refs=sorted(ids[code],key=int)
        abstract_ids=[p for p in refs if papers.get(p,{}).get("abstract_available")]
        codes.append(c|{"baseline_counts":by[code],"sampled_pmids":refs,"abstract_available_pmids":abstract_ids,
            "remaining_gates":["clinical_scope_equivalence_review","sample_precision_review","method_applicability_review"],
            "mapping_validated":False,"method_dispatch_authorized":False})
        for q in grouped_queries(c,plan["snapshot_date"]):
            if baseline_metric(q) is not None:continue
            h=q["query_sha256"]
            status="historical_or_planned_query_review" if h in used else "new_method_query_held"
            used.add(h)
            rows.append(q|{"scope_basis":"alternative_baseline_discovery","evidence_status":status,"dispatch_authorized":False})
    return {"summary":{"technical_pass_codes":len(codes),"held_followup_queries":len(rows),
        "codes_with_abstracts":sum(bool(c["abstract_available_pmids"]) for c in codes),
        "query_status_counts":dict(C.Counter(r["evidence_status"] for r in rows)),"dispatch_authorized":0},
        "codes":codes,"queries":rows}
