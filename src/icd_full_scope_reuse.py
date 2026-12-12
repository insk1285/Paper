"""Re-use exact, clean baseline responses without promoting ICD mapping validity."""
import collections as C
from icd_staged_expansion import gates,code_gate,BASE_METRICS

def count_evidence(row,current):
    hits=row["archive_matches"]
    clean={r["count"] for r in hits if r["clean"]}
    if len(clean)>1:return None,"archive_count_conflict"
    if current is not None:
        n=current.get("count")
        if current["status"]!="ok" or type(n) is not int or n<0:
            return None,"current_warning_or_error"
        if clean and n not in clean:return None,"archive_live_count_difference"
        return n,"current_exact_clean"
    if hits:
        if all(r["clean"] for r in hits) and len(clean)==1:
            return next(iter(clean)),"archive_exact_clean"
        return None,"archive_warning_or_error"
    return None,"planned_not_returned" if row["known_checkpoint_query"] else "new_exact_query"

def build_scope_review(packets,drafts,done,expanded,records):
    original={(r["code"],r["query"]):r for r in done.values()}
    expanded_by_hash={r["query_sha256"]:r for r in expanded}
    current=dict(original)
    for h,r in records.items():
        q=expanded_by_hash[h];k=(q["code"],q["query"])
        if k in current:raise ValueError("unexpected overlap with original")
        current[k]=r
    existing=gates(expanded,original,records)
    by=C.defaultdict(dict);metrics=[];next_queries=[]
    info={r["code"]:r for r in packets}
    for row in drafts:
        code=row["code"];metric=row["metric"];k=(code,row["query"])
        value,status=count_evidence(row,current.get(k))
        if metric in by[code]:raise ValueError("duplicate literal metric")
        by[code][metric]=value
        entry={"code":code,"metric":metric,"query":row["query"],"query_sha256":row["query_sha256"],
               "evidence_status":status,"count":value,"mapping_validated":False,"track":row["track"]}
        metrics.append(entry)
        if status=="new_exact_query" and not info[code]["scope_flags"] and row["track"]=="disease_mechanism_clinical":
            next_queries.append(entry|{"dispatch_status":"provisional_literal_discovery_candidate_not_dispatched"})
    out=[]
    for r in packets:
        c=r["code"]
        if c in existing:
            status=existing[c];method="existing_provisional"
        elif c in by:
            status=code_gate(by[c]);method="literal_exact_scope"
        else:
            status="no_literal_baseline";method="scope_review"
        out.append({"code":c,"label":r["label"],"chapter":r["chapter"],"track":r["track"],
                    "baseline_status":status,"scope_basis":method,"literal_counts":by.get(c,{}),
                    "scope_flags":r["scope_flags"],"mapping_validated":False,
                    "dispatch_authorized":False})
    next_queries.sort(key=lambda r:(-sum(v is not None for v in by[r["code"]].values()),r["code"],r["metric"]))
    summary={"codes":len(out),"existing_provisional_technical_pass":sum(x=="technical_baseline_pass" for x in existing.values()),
             "literal_technical_pass":sum(r["scope_basis"]=="literal_exact_scope" and r["baseline_status"]=="technical_baseline_pass" for r in out),
             "literal_clean_metrics":sum(r["count"] is not None for r in metrics),
             "literal_metric_status_counts":dict(C.Counter(r["evidence_status"] for r in metrics)),
             "code_baseline_status_counts":dict(C.Counter(r["baseline_status"] for r in out)),
             "distinct_low_scope_risk_discovery_candidates":len(next_queries),
             "distinct_low_scope_risk_candidate_codes":len({r["code"] for r in next_queries}),
             "validated_mappings":0,"new_pubmed_requests":0}
    return {"summary":summary,"codes":out,"literal_metrics":metrics,"candidate_queries":next_queries}
