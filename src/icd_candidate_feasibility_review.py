"""Join targeted literature/data-access reviews to the current screening snapshot, without upgrading evidence."""
import argparse, collections, json
from pathlib import Path

def key(r):
    return r["code"],r["research_type"]

def eligible(r):
    return r["same_chapter_status"]=="candidate_gap" and r["leave_one_out_supported"] is True

def read(p):
    return json.loads(p.read_text(encoding="utf-8"))

def build(digest, deep, registry):
    base=read(digest/"summary.json"); summary=read(deep/"summary.json")
    if base["source_run"]!=summary["source_run"]:raise ValueError("source run mismatch")
    candidates=read(deep/"candidate_deep_digest.json")
    if len(candidates)!=summary["candidate_briefs"]:raise ValueError("candidate count mismatch")
    lookup={key(r):r for r in candidates}
    if len(lookup)!=len(candidates):raise ValueError("duplicate candidate")
    initial=registry["reviews"]
    supplemental=[r for r in registry.get("supplemental_reviews",[]) if int(r["review_source_run"])<=int(base["source_run"])]
    rows=initial+supplemental; reviewed={key(r):r for r in rows}
    if len(reviewed)!=len(rows):raise ValueError("duplicate feasibility review")
    current_eligible={k for k,v in lookup.items() if eligible(v)}
    if registry["source_run"]==base["source_run"] and set(reviewed)!=current_eligible:
        raise ValueError("pinned review coverage mismatch")
    sources={}
    for review in rows:
        if review.get("analysis_ready") is not False or review.get("validated_novelty") is not False:
            raise ValueError("screening must not certify novelty or readiness")
        for s in review["sources"]:
            if s.get("files_downloaded") is not False or s.get("independence_verified") is not False:
                raise ValueError("unsupported source verification")
            if not s["source_url"].startswith("https://"):raise ValueError("missing source URL")
            ident=s["id"]
            if ident in sources and sources[ident]!=s:raise ValueError("conflicting source record")
            sources[ident]=s
    out=[]
    for k,c in sorted(lookup.items()):
        review=reviewed.get(k)
        review_run=review.get("review_source_run",registry["source_run"]) if review else None
        active=eligible(c)
        status=("reviewed_current_snapshot" if review_run==base["source_run"] else "prior_review_recheck_required") if review and active else ("reviewed_candidate_no_longer_meets_gate" if review else "pending_targeted_review" if active else "not_priority_gate")
        out.append({"code":k[0],"label":c["label"],"research_type":k[1],
            "current_priority_gate":active,"review_status":status,"review_source_run":review_run,
            "same_chapter_status":c["same_chapter_status"],"leave_one_out_supported":c["leave_one_out_supported"],
            "method_cue_supported_leads":c["method_cue_supported_leads"],
            "review":review,"analysis_ready":False,"validated_novelty":False})
    decisions=collections.Counter(r["review"]["decision"] for r in out if r["review"] and r["current_priority_gate"])
    present={key(r) for r in out}
    report={"source_run":base["source_run"],"review_source_run":registry["source_run"],
        "candidate_total":len(candidates),"priority_gate_candidates":len(current_eligible),
        "priority_candidates_with_curated_review":len(current_eligible&set(reviewed)),
        "current_snapshot_priority_reviews":sum(r["review_status"]=="reviewed_current_snapshot" for r in out),
        "priority_reviews_recheck_required":sum(r["review_status"]=="prior_review_recheck_required" for r in out),
        "priority_reviews_pending":len(current_eligible-set(reviewed)),
        "supplemental_review_entries":len(supplemental),"review_registry_entries":len(rows),"reviewed_candidates_absent":len(set(reviewed)-present),
        "review_source_reference_rows":sum(len(r["sources"]) for r in rows),"unique_source_records":len(sources),
        "prior_study_reference_rows":sum(len(r["prior_studies"]) for r in rows),
        "source_access_status_counts":dict(collections.Counter(s["access_status"] for s in sources.values())),
        "decision_counts_for_current_priority_candidates":dict(decisions),
        "direct_patient_assay_registry_leads":sum(any(s["evidence_kind"]=="patient_matching_assay" and s["access_status"] in {"public_file_listing","public_registry_record"} for s in r["review"]["sources"]) for r in out if r["review"] and r["current_priority_gate"]),
        "data_files_downloaded":0,"independent_cohorts_verified":0,"analysis_ready":0,"validated_novelty":0}
    return report,out,list(sources.values())

def readback_receipts(rows,review_path,output):
    receipts=[]
    for row in rows:
        rel=(row.get("review") or {}).get("file_readback_artifact")
        if not rel:continue
        parts=Path(rel).parts
        if len(parts)!=5 or parts[:3]!=("research","icd","evidence") or parts[-1]!="verified_manifest.json" or any(x in {"..","."} for x in parts):
            raise ValueError("invalid readback manifest location")
        path=review_path.parent.joinpath(*parts[2:])
        receipt=read(path)
        if receipt.get("analysis_ready") is not False or receipt.get("independent_cohort_verified") is not False or receipt.get("count_based_differential_expression_performed") is not False or receipt.get("unmatched_columns_used") is not False:
            raise ValueError("source readback cannot certify research readiness")
        if receipt.get("source_run")!=row["review_source_run"]:raise ValueError("receipt snapshot mismatch")
        matrix=receipt["matrix_file"];metadata=receipt["metadata_file"]
        for record,digest_key,size_key in ((matrix,"compressed_sha256","compressed_bytes"),(metadata,"sha256","bytes")):
            digest=record.get(digest_key,"")
            if len(digest)!=64 or any(c not in "0123456789abcdef" for c in digest) or record.get(size_key,0)<=0:
                raise ValueError("invalid source file readback")
        if matrix.get("downloaded") is not True or matrix.get("file_kind")!="TPM, not raw count matrix":raise ValueError("invalid matrix readback")
        labels=[s["exact_matrix_column"] for s in receipt["registry_samples"] if s["exact_matrix_column"]]
        if len(set(labels))!=len(labels) or len(labels)!=receipt["exact_matched_samples"] or len(receipt["registry_samples"])!=metadata["sample_count"]:
            raise ValueError("sample readback mismatch")
        if set(labels)&set(receipt["unmatched_matrix_columns"]) or set(labels)|set(receipt["unmatched_matrix_columns"])!=set(receipt["column_qc"]):
            raise ValueError("unmatched sample partition mismatch")
        if len(receipt["column_qc"])+1!=matrix["column_count"]:raise ValueError("matrix column count mismatch")
        if any(v["finite_nonnegative"]+sum(v["invalid_values"].values())!=matrix["feature_rows"] for v in receipt["column_qc"].values()):raise ValueError("matrix QC row count mismatch")
        receipts.append(receipt)
    if receipts:
        (output/"processed_source_readbacks.json").write_text(json.dumps(receipts,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    return receipts

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--digest",required=True,type=Path)
    p.add_argument("--deep",required=True,type=Path)
    p.add_argument("--reviews",required=True,type=Path)
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args()
    report,rows,sources=build(a.digest,a.deep,read(a.reviews))
    a.output.mkdir(parents=True,exist_ok=True)
    receipts=readback_receipts(rows,a.reviews,a.output)
    report["processed_data_file_readbacks"]=len(receipts)
    report["metadata_file_readbacks"]=len(receipts)
    report["readback_file_scope"]="Recorded TH file receipts; actual files are not included in this offline artifact. Legacy data_files_downloaded counts analysis-package source flags only."
    for name,value in (("summary.json",report),("candidate_feasibility_reviews.json",rows),("reviewed_data_sources.json",sources)):
        (a.output/name).write_text(json.dumps(value,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print("ICD_CANDIDATE_FEASIBILITY",json.dumps(report,sort_keys=True),flush=True)
if __name__=="__main__":main()
