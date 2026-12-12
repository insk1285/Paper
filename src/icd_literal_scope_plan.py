"""Expand provisional research discovery by exact literal-scope evidence.

This is a reviewed planning tier, not authorization to dispatch or ICD validation.
Keep the existing 224-code collector's immutable query digest untouched.
"""
import collections as C
from icd_full_scope import grouped_queries
from icd_mapping_expansion import disposition
from icd_staged_expansion import baseline_metric
from icd_full_scope_reuse import count_evidence

def build_plan(manifest,scope,packets,history,original_tasks,done,expanded,records):
    info={r["code"]:r for r in packets}
    labels={r["code"]:r for r in manifest["rows"]}
    current={(r["code"],r["query"]):r for r in done.values()}
    known={(r["code"],r["query"]) for r in original_tasks}|{(r["code"],r["query"]) for r in expanded}
    expansion_by={r["query_sha256"]:r for r in expanded}
    for h,r in records.items():
        q=expansion_by[h];current[(q["code"],q["query"])]=r
    reviewed=[];queries=[];repairs=[]
    for row in scope["codes"]:
        code=row["code"];p=info[code]
        if row["scope_basis"]=="existing_provisional":continue
        flags=p["scope_flags"]
        disease=row["track"]=="disease_mechanism_clinical"
        literal=p.get("literal_draft")
        if not literal:
            state="no_literal_scope"
        elif not disease:
            state="special_track_review"
        elif flags:
            state="semantic_scope_review"
        elif row["baseline_status"]=="technical_baseline_pass":
            state="provisional_literal_technical_pass"
        else:
            state="baseline_repair_or_discovery"
        reviewed.append({"code":code,"label":row["label"],"chapter":row["chapter"],"track":row["track"],"status":state,
            "scope_flags":flags,"baseline_status":row["baseline_status"],"literal_query_base":literal,"validated_mapping":False,
            "dispatch_authorized":False})
        if state not in {"provisional_literal_technical_pass","baseline_repair_or_discovery"}:continue
        mapped={"code":code,"query_base":literal}
        for q in grouped_queries(mapped,manifest["snapshot_date"]):
            k=(code,q["query"]);hits=history.get(k,[])
            prior=current.get(k)
            r=q|{"archive_matches":hits,"known_checkpoint_query":k in known,"track":row["track"]}
            value,status=count_evidence(r,prior)
            item={"code":code,"chapter":row["chapter"],"query":q["query"],"query_sha256":q["query_sha256"],
                "metrics":q["metrics"],"scope_basis":"WHO_label_literal_tiab","count":value,"evidence_status":status,
                "reconciliation_status":disposition(hits,k in known),"validated_mapping":False,"dispatch_authorized":False}
            if state=="provisional_literal_technical_pass":
                queries.append(item)
            elif baseline_metric(q) is not None:
                repairs.append(item)
    queries.sort(key=lambda r:(r["chapter"],r["code"],r["query"]))
    repairs.sort(key=lambda r:(r["chapter"],r["code"],r["query"]))
    if len({(r["code"],r["query"]) for r in queries+repairs})!=len(queries)+len(repairs):
        raise ValueError("duplicate literal plan")
    return {"summary":{"reviewed_additional_codes":len(reviewed),"status_counts":dict(C.Counter(r["status"] for r in reviewed)),
        "provisional_literal_codes":sum(r["status"]=="provisional_literal_technical_pass" for r in reviewed),
        "literal_precision_and_question_queries":len(queries),
        "literal_query_evidence_status":dict(C.Counter(r["evidence_status"] for r in queries)),
        "baseline_repair_codes":len({r["code"] for r in repairs}),"baseline_repair_queries":len(repairs),
        "baseline_repair_evidence_status":dict(C.Counter(r["evidence_status"] for r in repairs)),
        "validated_mappings":0,"dispatch_authorized":0,"new_pubmed_requests":0},
        "codes":reviewed,"literal_query_plan":queries,"baseline_repair_plan":repairs}
