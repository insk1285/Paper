"""Join source-reviewed dataset records to exploratory research candidate questions."""
import collections as C
def join(candidates,registry):
    by=C.defaultdict(list)
    seen=set()
    for row in registry:
        if row["id"] in seen:raise ValueError("duplicate dataset ID")
        seen.add(row["id"])
        if row["file_verified"] or row["independence_verified"] or row["validated_novelty"]:
            raise ValueError("unverified registry must not promote readiness")
        by[(row["code"],row["technology"])].append(row)
    out=[]
    for c in candidates:
        rows=by[(c["code"],c["technology"])]
        direct=[r for r in rows if r["fit"]=="direct_candidate"]
        public=[r for r in direct if r["access"].startswith("public_") or r["access"] in {"repository_record_found_files_unverified","publication_reports_summary_statistics"}]
        groups=sorted({r["study_group"] for r in public})
        status=("multiple_study_groups_to_check" if len(groups)>=2 else "one_direct_source_to_check" if groups else
                "direct_source_access_unverified" if direct else "reference_only" if rows else "source_discovery_required")
        out.append({"code":c["code"],"technology":c["technology"],"candidate_status":status,
                    "dataset_ids":[r["id"] for r in rows],"direct_dataset_ids":[r["id"] for r in public],
                    "direct_study_groups":groups,"roles":c["dataset_roles"],
                    "independence_verified":False,"files_verified":False,"validated_novelty":False})
    return {"summary":{"registry_records":len(registry),"candidate_questions":len(out),
        "questions_with_source_records":sum(bool(r["dataset_ids"]) for r in out),
        "questions_with_direct_public_source_candidates":sum(bool(r["direct_dataset_ids"]) for r in out),
        "questions_with_multiple_candidate_study_groups":sum(len(r["direct_study_groups"])>=2 for r in out),
        "status_counts":dict(C.Counter(r["candidate_status"] for r in out)),
        "verified_dataset_roles":0,"validated_novelty":0},"candidate_review":out}
