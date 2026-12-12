"""Frozen, bounded molecular-subtype literature discovery.

Reuse the serial ESearch/EFetch collector. The plan contains only the 552
reviewed unflagged literal disease discovery queries, minus exact overlaps.
Counts are co-mention discovery evidence, not subtype prevalence or novelty.
"""
import collections as C
import hashlib,json
from pathlib import Path
from icd_subtype_research import TYPING
from icd_atlas_collection import queue as atlas_queue
from icd_query_evidence import analysis_count,classify

SOURCE_RUN=48971639667
SOURCE_HEAD="bc6e52959ca18e0b9e837b569371fd7c2e732989"
SOURCE_CHECKPOINT=48964298298
WHO_SHA="344c571aa9aed3b9ad1c80261b7828c45cfb5fc0b1a5da64aecef354dff5b3d9"
RESERVE=40
TYPING_V1='("molecular subtype"[tiab] OR "molecular subtypes"[tiab] OR endotype*[tiab] OR "molecular stratification"[tiab] OR "molecular classification"[tiab] OR "molecular heterogeneity"[tiab] OR "molecular taxonomy"[tiab])'

def h(s):return hashlib.sha256(s.encode()).hexdigest()
def digest(p):return h(json.dumps(p,sort_keys=True,separators=(",",":"),ensure_ascii=False))
def hashes(tasks,rows,literal,repair,atlas):
    return {h(r["query"]) for r in tasks}|{r["query_sha256"] for r in rows+(literal["rows"] if literal else [])+(repair["rows"] if repair else [])+(atlas["rows"] if atlas else [])}

def literal(label):
    from icd_whole_scope_atlas import literal_base
    return literal_base(label)

def make_query(label):
    base=literal(label)
    if not base:raise ValueError("no exact literal disease scope")
    return "("+base+") AND "+TYPING_V1

def build(manifest,packets,detail,original_hash,prior_hashes,archive_hashes):
    if manifest["source_sha256"]!=WHO_SHA or TYPING!=TYPING_V1:
        raise ValueError("source scope/version mismatch")
    cats={r["code"]:r for r in manifest["rows"]}
    p={r["code"]:r for r in packets};inv={r["code"]:r for r in detail["category_discovery_inventory"]}
    if len(cats)!=2090 or set(cats)!=set(p) or set(cats)!=set(inv):
        raise ValueError("subtype category inventory mismatch")
    grouped=C.defaultdict(list)
    for code,r in sorted(inv.items()):
        cat=cats[code];pkt=p[code]
        if r["label"]!=cat["label"] or pkt["label"]!=cat["label"] or r["scope_flags"]!=pkt["scope_flags"]:
            raise ValueError("subtype scope identity mismatch")
        if cat["non_disease_or_special"] or pkt["scope_flags"] or not pkt["literal_draft"]:
            if r["query"] is not None:raise ValueError("unsafe subtype query scope")
            continue
        query=make_query(cat["label"])
        if pkt["literal_draft"]!=literal(cat["label"]) or r["query"]!=query or r["query_sha256"]!=h(query):
            raise ValueError("subtype literal changed")
        if r["dispatch_authorized"] or r["validated_mapping"]:raise ValueError("source draft promoted")
        grouped[h(query)].append(code)
    unique={r["query_sha256"]:r for r in detail["distinct_category_queries"]}
    if len(unique)!=552 or set(unique)!=set(grouped) or sum(len(x) for x in grouped.values())!=552:
        raise ValueError("reviewed 552-query inventory mismatch")
    rows=[];overlap=[]
    for key,codes in sorted(grouped.items()):
        u=unique[key];code=codes[0];cat=cats[code]
        if u["codes"]!=codes or u["query"]!=make_query(cat["label"]) or u["dispatch_authorized"]:
            raise ValueError("subtype query group mismatch")
        if key in prior_hashes|archive_hashes:
            overlap.append({"query_sha256":key,"codes":codes,"reason":"exact_prior_or_archive_query"})
            continue
        if u["status"]!="new_category_subtype_discovery_held":
            raise ValueError("unreviewed subtype source status")
        rows.append({"query_sha256":key,"query":u["query"],"code":code,"codes":codes,"chapter":cat["chapter"],
                     "labels":[cats[c]["label"] for c in codes],"scope_flags":[],"kind":"molecular_subtype_discovery",
                     "metric":"molecular_typing_literature_co_mentions"})
    plan={"version":1,"source_run":SOURCE_RUN,"source_head":SOURCE_HEAD,"source_checkpoint":SOURCE_CHECKPOINT,
          "who_sha256":WHO_SHA,"original_plan_sha256":original_hash,"reviewed_queries":552,"overlaps":overlap,
          "rows":sorted(rows,key=lambda r:(r["chapter"],r["code"],r["query_sha256"])),
          "validated_mapping":False,"validated_subtype_assignment":False,"validated_novelty":False}
    validate(plan,original_hash,prior_hashes)
    return plan

def validate(plan,original_hash,prior_hashes):
    if (plan["version"],plan["source_run"],plan["source_head"],plan["source_checkpoint"],plan["who_sha256"],plan["original_plan_sha256"],plan["reviewed_queries"])!=(1,SOURCE_RUN,SOURCE_HEAD,SOURCE_CHECKPOINT,WHO_SHA,original_hash,552):
        raise ValueError("subtype source provenance mismatch")
    if any(plan[k] is not False for k in ("validated_mapping","validated_subtype_assignment","validated_novelty")):
        raise ValueError("subtype scope promoted")
    ids={r["query_sha256"] for r in plan["rows"]};over={r["query_sha256"] for r in plan["overlaps"]}
    if len(ids)!=len(plan["rows"]) or len(over)!=len(plan["overlaps"]) or ids&over or ids&prior_hashes or len(ids)+len(over)!=552:
        raise ValueError("subtype query inventory overlap")
    for row in plan["rows"]:
        if row["kind"]!="molecular_subtype_discovery" or row["metric"]!="molecular_typing_literature_co_mentions" or row["scope_flags"] or row["codes"]!=sorted(set(row["codes"])) or not row["codes"] or row["code"]!=row["codes"][0] or len(row["codes"])!=len(row["labels"]):
            raise ValueError("subtype scope mismatch")
        if h(row["query"])!=row["query_sha256"] or any(make_query(label)!=row["query"] for label in row["labels"]):
            raise ValueError("subtype query changed")

def freeze(review,root,tasks,rows,literal_plan,repair,atlas,original_hash):
    from icd_offline_batch import inputs
    from icd_mapping_expansion import historical
    m,_,_,_=inputs(root)
    def read(n):return json.loads((review/n).read_text(encoding="utf-8"))
    s=read("summary.json")
    if s["source_run"]!=SOURCE_CHECKPOINT or s["molecular_subtype_research"]["distinct_category_discovery_queries"]!=552:
        raise ValueError("wrong subtype evidence artifact")
    return build(m,read("full_scope_collection_registry.json"),read("molecular_subtype_research.json"),original_hash,
                 hashes(tasks,rows,literal_plan,repair,atlas),{h(query) for _,query in historical(root,m)})

def records(plan,state):
    if plan is None:return {}
    rs=state.get("subtype_records",{})
    by={r["query_sha256"]:r for r in plan["rows"]}
    if not isinstance(rs,dict) or not set(rs)<=set(by):raise ValueError("subtype record outside plan")
    for key,r in rs.items():
        if r["query_sha256"]!=key or r["query"]!=by[key]["query"] or r["code"]!=by[key]["code"] or r["status"] not in {"ok","query_warning"}:
            raise ValueError("subtype response identity mismatch")
    return rs

def restore(state,original_hash,prior_hashes):
    keys={"subtype_plan","subtype_plan_sha256","subtype_records"}
    if not keys&set(state):return None
    if not keys<=set(state):raise ValueError("incomplete subtype state")
    p=state["subtype_plan"];validate(p,original_hash,prior_hashes)
    if digest(p)!=state["subtype_plan_sha256"]:raise ValueError("subtype plan digest changed")
    records(p,state)
    return p

def activate(state,plan):
    if any(k in state for k in ("subtype_plan","subtype_plan_sha256","subtype_records")):
        raise ValueError("subtype plan already active")
    state["subtype_plan"]=plan;state["subtype_plan_sha256"]=digest(plan);state["subtype_records"]={}
    return plan

def pending(plan,state):
    if plan is None:return []
    rs=records(plan,state);by=C.defaultdict(C.deque)
    for row in plan["rows"]:
        if row["query_sha256"] not in rs:by[row["chapter"]].append(row)
    out=[]
    while by:
        for chapter in sorted(list(by)):
            out.append(by[chapter].popleft())
            if not by[chapter]:del by[chapter]
    return out

def queue(existing,literal_plan,repair,atlas,subtype,budget=400,first=None):
    pools={k:list(v) for k,v in zip(("existing","literal","repair","atlas","subtype"),(existing,literal_plan,repair,atlas,subtype))}
    if not pools["subtype"] and first not in {r["query_sha256"] for r in pools["subtype"]}:
        return atlas_queue(existing,literal_plan,repair,atlas,budget,first)
    prefix=[]
    if first:
        for k,rows in pools.items():
            for i,r in enumerate(rows):
                if r["query_sha256"]==first:
                    prefix=[(k,rows.pop(i))];break
            if prefix:break
        if not prefix:raise ValueError("reviewed in-flight query no longer pending")
    remain=budget-len(prefix)
    if remain<0:raise ValueError("invalid subtype budget")
    reserve=min(len(pools["subtype"]),remain,max(0,RESERVE-sum(k=="subtype" for k,_ in prefix)))
    cap=remain-reserve
    core=atlas_queue(pools["existing"],pools["literal"],pools["repair"],pools["atlas"],cap) if cap else []
    n=min(len(pools["subtype"]),remain-len(core))
    s=C.deque(("subtype",r) for r in pools["subtype"][:n]);other=C.deque(core)
    out=prefix
    while s or other:
        for _ in range(min(4,len(s))):out.append(s.popleft())
        for _ in range(min(36,len(other))):out.append(other.popleft())
    if len(out)>budget or len({r["query_sha256"] for _,r in out})!=len(out):
        raise ValueError("subtype shared budget or duplicate query")
    return out

def summarize(plan,state):
    if plan is None:return {"active":False,"planned_queries":0,"returned":0,"raw_clean":0,"remaining":0}
    rs=records(plan,state)
    return {"active":True,"reviewed_queries":plan["reviewed_queries"],"planned_queries":len(plan["rows"]),
            "overlap_holds":len(plan["overlaps"]),"returned":len(rs),"raw_clean":sum(r["status"]=="ok" for r in rs.values()),
            "remaining":len(plan["rows"])-len(rs),"plan_sha256":digest(plan),"validated_subtype_assignments":0}

def append_index(index,plan,state):
    if plan is None:return
    from icd_paper_corpus import add_checkpoint
    rs=records(plan,state)
    for row in plan["rows"]:
        if row["query_sha256"] not in rs:continue
        v=rs[row["query_sha256"]]
        # Co-mention literature link only; never a denominator or subtype assignment.
        for code in row["codes"]:
            add_checkpoint(index,{row["query_sha256"]:v|{"code":code,"kind":"molecular_subtype_discovery","metric":row["metric"]}})

def evidence(plan,state,metadata=None):
    metadata=metadata or {};rs=records(plan,state);out=[];ids=set();codes=set()
    for row in plan["rows"] if plan else []:
        r=rs.get(row["query_sha256"])
        if r is None:continue
        quality,count=classify(r)
        samples=r.get("sample_pmids",[]) if r["status"]=="ok" else []
        ids.update(samples)
        if samples:codes.update(row["codes"])
        out.append({"query_sha256":row["query_sha256"],"codes":row["codes"],"query":row["query"],
                    "source_status":r["status"],"count_evidence_status":quality,"co_mention_count":count,
                    "sample_pmids":samples,"response_sha256":r.get("response_sha256"),
                    "scope":"provisional_category_typing_literature","validated_subtype_assignment":False})
    enriched=ids&set(metadata)
    from icd_molecular_subtype import complete
    return {"summary":{"queries_returned":len(out),"analysis_usable":sum(r["co_mention_count"] is not None for r in out),
             "unique_sampled_pmids":len(ids),"codes_with_samples":len(codes),"enriched_sample_pmids":len(enriched),
             "sample_abstracts":sum(bool(metadata[p].get("abstract_available")) for p in enriched),
             "sample_subtype_extracted_abstracts":sum(complete(metadata[p]) for p in enriched),
             "validated_subtype_assignments":0,"validated_novelty":0},"rows":out}

def groups(plan,state):
    return [{"query_sha256":r["query_sha256"],"pmids":r["sample_pmids"],"codes":r["codes"]}
            for r in evidence(plan,state)["rows"] if r["sample_pmids"]]
