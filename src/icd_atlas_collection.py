"""Serial discovery tier from the reviewed complete ICD atlas.

Keep phenotype samples separate from category samples. Only exact new
queries with a source-reviewed scope may run; no retries of warned queries,
no parent denominator promotion, no new PubMed client.
"""
import argparse,collections as C,json
from pathlib import Path
from icd_paper_corpus import hash_text,write
from icd_whole_scope_atlas import literal_base,special_queries
from icd_precision_screen import queries as precision_queries
from icd_staged_expansion import BASE_METRICS,baseline_metric
from icd_repair_collection import queue as core_queue
from icd_mapping_expansion import RESERVED,RESIDUAL,COMPOSITE,REFERENCE

SOURCE_RUN=48963780920
SOURCE_HEAD="0a8fd243ad9f8e95fac39c9f9f8b27384ac945ef"
WHO_SHA="344c571aa9aed3b9ad1c80261b7828c45cfb5fc0b1a5da64aecef354dff5b3d9"
MESH_SHA="ccd4d0d33bebfd4c836a59e7dd0c635b1d4e20c4f5a6abc55e2eb0ba4c8716dd"
SNAPSHOT="2026-12-09"
RESERVE=40
CATEGORY_KINDS={"category_baseline","special_question"}

def digest(plan):
    return hash_text(json.dumps(plan,sort_keys=True,separators=(",",":"),ensure_ascii=False))

def old_hashes(tasks,base_rows,literal,repair):
    return {hash_text(r["query"]) for r in tasks}|{r["query_sha256"] for r in base_rows+(literal["rows"] if literal else [])+(repair["rows"] if repair else [])}

def safe_flags(category):
    permitted={"track_specific_applicability","compound_or_qualified_scope"} if category["category_pool"]=="special_track_draft" else set()
    return set(category["scope_flags"])<=permitted

def build(atlas,original_hash,prior_hashes,archive_hashes):
    s=atlas["summary"]
    if (s["categories"],s["category_query_rows"],s["distinct_subphenotype_queries"],s["who_sha256"],s["mesh_sha256"])!=(2090,53515,683,WHO_SHA,MESH_SHA):
        raise ValueError("reviewed atlas inventory mismatch")
    categories={r["code"]:r for r in atlas["categories"]}
    if len(categories)!=2090:raise ValueError("category inventory mismatch")
    used=set(prior_hashes)|set(archive_hashes)
    by=C.defaultdict(list)
    for r in atlas["category_queries"]:by[r["code"]].append(r)
    rows=[];holds=C.Counter()
    for code,cat in sorted(categories.items()):
        if cat["category_pool"] not in {"category_scope_draft","special_track_draft"}:continue
        if not safe_flags(cat):
            holds["scope_flags_require_review"]+=1;continue
        base=literal_base(cat["label"])
        if not base:
            holds["literal_scope_missing"]+=1;continue
        qs=precision_queries({"query_base":base},SNAPSHOT)
        recent=next((r for r in by[code] if r["scope_id"]=="category:"+code and r["query"]==qs["2021_2025"]),None)
        # A previously warned/contradictory denominator is not a clean
        # starting point for related queries. Do not automatically retry it.
        if not recent or recent["evidence_status"] not in {"archive_exact_clean","current_exact_clean","new_exact_query"}:
            holds["recent_baseline_review"]+=1;continue
        if recent["count"]==0:
            holds["recent_baseline_zero_review"]+=1;continue
        chosen_recent=None
        candidates=[]
        for r in by[code]:
            if r["scope_id"]!="category:"+code or r["evidence_status"]!="new_exact_query" or r["active_plan_member"]:continue
            m=baseline_metric(r)
            h=r["query_sha256"]
            if not m or r["query"]!=qs[m] or h in used:continue
            used.add(h)
            candidates.append({"query_sha256":h,"query":r["query"],"code":code,"chapter":cat["chapter"],"kind":"category_baseline",
                "metric":m,"label":cat["label"],"track":cat["track"],"query_base":base,"scope_flags":cat["scope_flags"]})
            if m=="2021_2025":chosen_recent=h
        if recent["evidence_status"]=="new_exact_query" and chosen_recent is None:
            # No usable denominator. Keep any other exact baseline counts,
            # but do not dispatch related special questions.
            rows.extend(candidates);holds["recent_query_overlap"]+=1;continue
        rows.extend(candidates)
        if cat["category_pool"]!="special_track_draft":continue
        if recent["count"] is not None and (type(recent["count"]) is not int or recent["count"]<=0):
            holds["recent_baseline_review"]+=1;continue
        allowed={r["query_sha256"]:r for r in special_queries(code,cat["track"],base,SNAPSHOT) if r["metrics"][0].startswith("special:")}
        for r in by[code]:
            h=r["query_sha256"]
            if r["scope_id"]!="category:"+code or r["evidence_status"]!="new_exact_query" or h in used or h not in allowed:continue
            if r["query"]!=allowed[h]["query"]:raise ValueError("special query identity mismatch")
            used.add(h)
            rows.append({"query_sha256":h,"query":r["query"],"code":code,"chapter":cat["chapter"],"kind":"special_question",
                "metric":allowed[h]["metrics"][0],"label":cat["label"],"track":cat["track"],"query_base":base,
                "scope_flags":cat["scope_flags"],"recent_prerequisite":chosen_recent,
                "pinned_recent_count":recent["count"] if chosen_recent is None else None})
    phenotypes={r["phenotype_id"]:r for r in atlas["phenotypes"]}
    if len(phenotypes)!=13100:raise ValueError("phenotype inventory mismatch")
    for q in atlas["subphenotype_queries"]:
        h=q["query_sha256"]
        if q["evidence_status"]!="new_subphenotype_discovery_review" or h in used:continue
        links=[phenotypes[k] for k in q["phenotype_ids"]]
        if not links or any(r["status"]!="anchored_subphenotype_discovery_review" or r["kind"] not in {"child","inclusion"} or r["query"]!=q["query"] or r["query_sha256"]!=h for r in links):
            raise ValueError("phenotype link identity mismatch")
        parents=sorted({r["parent_code"] for r in links})
        if parents!=q["parent_codes"] or any(categories[p]["official_scope"]["non_disease_or_special"] for p in parents):
            raise ValueError("phenotype parent scope mismatch")
        used.add(h)
        rows.append({"query_sha256":h,"query":q["query"],"code":parents[0],"chapter":categories[parents[0]]["chapter"],
            "kind":"subphenotype","metric":"recent_subphenotype_discovery","parent_codes":parents,
            "phenotypes":[{k:r[k] for k in ("phenotype_id","parent_code","child_code","kind","label","mesh_id","concept_id")} for r in links]})
    plan={"version":1,"source_run":SOURCE_RUN,"source_head":SOURCE_HEAD,"original_plan_sha256":original_hash,
          "who_sha256":WHO_SHA,"mesh_sha256":MESH_SHA,"snapshot_date":SNAPSHOT,
          "scope_hold_counts":dict(holds),"rows":sorted(rows,key=lambda r:(r["kind"],r["chapter"],r["code"],r["query_sha256"])),
          "validated_mapping":False,"parent_equivalence_validated":False,"validated_novelty":False}
    validate(plan,original_hash,prior_hashes)
    if sum(r["kind"]=="subphenotype" for r in rows)!=683:raise ValueError("reviewed phenotype inventory changed")
    return plan

def validate(plan,h,prior_hashes):
    if (plan["version"],plan["source_run"],plan["source_head"],plan["original_plan_sha256"],plan["who_sha256"],plan["mesh_sha256"],plan["snapshot_date"])!=(1,SOURCE_RUN,SOURCE_HEAD,h,WHO_SHA,MESH_SHA,SNAPSHOT):
        raise ValueError("atlas plan provenance mismatch")
    if plan["validated_mapping"] or plan["parent_equivalence_validated"] or plan["validated_novelty"]:raise ValueError("invalid promoted atlas scope")
    by={r["query_sha256"]:r for r in plan["rows"]}
    if not by or len(by)!=len(plan["rows"]) or set(by)&prior_hashes:raise ValueError("atlas query overlap")
    for q,row in by.items():
        if q!=hash_text(row["query"]):raise ValueError("atlas query hash mismatch")
        if row["kind"] in CATEGORY_KINDS:
            pool="special_track_draft" if row["track"]!="disease_mechanism_clinical" else "category_scope_draft"
            if not safe_flags(row|{"category_pool":pool}) or row["query_base"]!=literal_base(row["label"]):
                raise ValueError("atlas category scope changed")
            if row["kind"]=="category_baseline":
                expected=precision_queries(row,SNAPSHOT).get(row["metric"])
                if row["metric"] not in BASE_METRICS or expected!=row["query"]:raise ValueError("atlas baseline mismatch")
            else:
                valid={x["query_sha256"] for x in special_queries(row["code"],row["track"],row["query_base"],SNAPSHOT) if x["metrics"]==[row["metric"]]}
                if q not in valid:raise ValueError("atlas special query mismatch")
                dep=row["recent_prerequisite"]
                if dep:
                    r=by.get(dep,{})
                    if r.get("kind")!="category_baseline" or r.get("metric")!="2021_2025" or r.get("code")!=row["code"]:raise ValueError("atlas special dependency mismatch")
                elif type(row["pinned_recent_count"]) is not int or row["pinned_recent_count"]<=0:raise ValueError("atlas special baseline missing")
        elif row["kind"]=="subphenotype":
            ph=row["phenotypes"]
            if not ph or sorted({r["parent_code"] for r in ph})!=row["parent_codes"] or row["code"]!=row["parent_codes"][0]:
                raise ValueError("atlas phenotype scope mismatch")
            for p in ph:
                label=p["label"];base=literal_base(label)
                if not p["mesh_id"] or not p["concept_id"] or not base or p["kind"] not in {"child","inclusion"} or RESERVED.fullmatch(label) or RESIDUAL.search(label) or COMPOSITE.search(label) or REFERENCE.search(label) or "[" in label or "]" in label:
                    raise ValueError("unreviewed phenotype scope")
                if precision_queries({"query_base":base},SNAPSHOT)["2021_2025"]!=row["query"]:raise ValueError("phenotype query mismatch")
        else:raise ValueError("unknown atlas kind")

def records(plan,state):
    if plan is None:return {}
    r=state.get("atlas_records",{})
    allowed={x["query_sha256"]:x for x in plan["rows"]}
    if not isinstance(r,dict) or not set(r)<=set(allowed):raise ValueError("atlas result outside plan")
    for h,v in r.items():
        q=allowed[h]
        if v["query_sha256"]!=h or v["query"]!=q["query"] or v["code"]!=q["code"] or v["status"] not in {"ok","query_warning"}:
            raise ValueError("atlas result identity mismatch")
    return r

def restore(state,h,prior_hashes):
    keys={"atlas_plan","atlas_plan_sha256","atlas_records"}
    if not keys&set(state):return None
    if not keys<=set(state):raise ValueError("incomplete atlas checkpoint")
    plan=state["atlas_plan"];validate(plan,h,prior_hashes)
    if digest(plan)!=state["atlas_plan_sha256"]:raise ValueError("atlas checkpoint digest mismatch")
    records(plan,state)
    return plan

def activate(state,plan):
    if any(k in state for k in ("atlas_plan","atlas_plan_sha256","atlas_records")):raise ValueError("atlas already active")
    state["atlas_plan"]=plan;state["atlas_plan_sha256"]=digest(plan);state["atlas_records"]={}
    return plan

def read_atlas(path):
    return {k:json.loads((path/(k+".json")).read_text()) for k in ("summary","categories","category_queries","phenotypes","subphenotype_queries")}

def freeze(path,root,tasks,base_rows,literal,repair,h):
    from icd_offline_batch import inputs
    from icd_mapping_expansion import historical
    m,_,_,_=inputs(root)
    return build(read_atlas(path),h,old_hashes(tasks,base_rows,literal,repair),{hash_text(q) for _,q in historical(root,m)})

def eligible(row,rs):
    if row["kind"]!="special_question" or not row["recent_prerequisite"]:return True
    dep=rs.get(row["recent_prerequisite"],{})
    return dep.get("status")=="ok" and type(dep.get("count")) is int and dep["count"]>0

def pending(plan,state):
    if plan is None:return []
    rs=records(plan,state)
    by=C.defaultdict(C.deque)
    for r in plan["rows"]:
        if r["query_sha256"] not in rs and eligible(r,rs):by[(r["kind"],r["chapter"])].append(r)
    out=[]
    # Round-robin across both research type and ICD chapter.
    while by:
        for key in sorted(list(by)):
            out.append(by[key].popleft())
            if not by[key]:del by[key]
    return out

def queue(existing,literal,repair,atlas,budget=400,first=None):
    pools={"existing":list(existing),"literal":list(literal),"repair":list(repair),"atlas":list(atlas)}
    prefix=[]
    if first:
        for kind,rows in pools.items():
            for i,r in enumerate(rows):
                if r["query_sha256"]==first:
                    prefix=[(kind,rows.pop(i))];break
            if prefix:break
        if not prefix:raise ValueError("reviewed in-flight query no longer pending")
    remain=budget-len(prefix)
    if remain<0:raise ValueError("invalid shared budget")
    reserve=min(len(pools["atlas"]),remain,max(0,RESERVE-sum(k=="atlas" for k,_ in prefix)))
    cap=remain-reserve
    core=core_queue(pools["existing"],pools["literal"],pools["repair"],cap) if cap else []
    n=min(len(pools["atlas"]),remain-len(core))
    selected=core+[("atlas",r) for r in pools["atlas"][:n]]
    # Each pool receives time early in the same serial stage. No parallelism.
    by=C.defaultdict(C.deque)
    for k,r in selected:by[k].append(r)
    out=prefix
    while any(by.values()):
        for k,chunk in (("atlas",4),("repair",4),("literal",8),("existing",24)):
            for _ in range(min(chunk,len(by[k]))):out.append((k,by[k].popleft()))
    if len(out)>budget or len({r["query_sha256"] for _,r in out})!=len(out):raise ValueError("atlas shared budget overlap")
    return out

def summarize(plan,state):
    if plan is None:return {"active":False,"planned_queries":0,"returned":0,"clean":0,"eligible_remaining":0,"held_remaining":0}
    rs=records(plan,state);rows=plan["rows"];left=[r for r in rows if r["query_sha256"] not in rs]
    return {"active":True,"planned_queries":len(rows),"planned_by_kind":dict(C.Counter(r["kind"] for r in rows)),
        "category_codes":len({r["code"] for r in rows if r["kind"] in CATEGORY_KINDS}),
        "subphenotype_parent_codes":len({p for r in rows if r["kind"]=="subphenotype" for p in r["parent_codes"]}),
        "returned":len(rs),"clean":sum(r["status"]=="ok" for r in rs.values()),
        "eligible_remaining":sum(eligible(r,rs) for r in left),"held_remaining":sum(not eligible(r,rs) for r in left),
        "returned_by_kind":dict(C.Counter(r["kind"] for r in rows if r["query_sha256"] in rs)),
        "scope_hold_counts":plan["scope_hold_counts"],"plan_sha256":digest(plan),"validated_novelty":0}

def append_index(index,plan,state):
    if plan is None:return
    from icd_paper_corpus import add_checkpoint
    by={r["query_sha256"]:r for r in plan["rows"]}
    add_checkpoint(index,{h:v|{"kind":"atlas_category_discovery","metric":by[h]["kind"]+":"+by[h]["metric"]} for h,v in records(plan,state).items() if by[h]["kind"] in CATEGORY_KINDS})

def phenotype_evidence(plan,state):
    if plan is None:return {"summary":{"queries_returned":0,"unique_sampled_pmids":0,"parent_codes_with_samples":0},"rows":[]}
    rs=records(plan,state);rows=[];ids=set();parents=set()
    for r in plan["rows"]:
        if r["kind"]!="subphenotype" or r["query_sha256"] not in rs:continue
        v=rs[r["query_sha256"]]
        samples=v.get("sample_pmids",[]) if v["status"]=="ok" else []
        ids.update(samples)
        if samples:parents.update(r["parent_codes"])
        rows.append({"query_sha256":r["query_sha256"],"phenotypes":r["phenotypes"],"parent_codes":r["parent_codes"],
            "status":v["status"],"count":v["count"] if v["status"]=="ok" else None,"sample_pmids":samples,
            "response_sha256":v.get("response_sha256"),"parent_equivalence_validated":False})
    return {"summary":{"queries_returned":len(rows),"unique_sampled_pmids":len(ids),"parent_codes_with_samples":len(parents),
             "validated_parent_counts":0},"rows":rows}
