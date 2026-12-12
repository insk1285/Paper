"""All-ICD research intelligence: evidence-based counts, question intersections, review queues."""
import collections as C
import math,statistics
from icd_question_counts import QUESTIONS
from icd_precision_gap_live import TECH,features,CALIPERS
from icd_query_evidence import plan_count

ROLES={
 "gwas_eas":("ancestry_specific_GWAS","independent_East_Asian_replication","phenotype_harmonization"),
 "pqtl_mr":("protein_QTL_instruments","outcome_GWAS","instrument_and_colocalization_review"),
 "mr_coloc":("exposure_GWAS_or_QTL","outcome_GWAS","regional_summary_statistics"),
 "eqtl_tissue":("tissue_specific_eQTL","disease_GWAS","relevant_tissue_validation"),
 "gwas_single_cell":("disease_GWAS","disease_relevant_cell_atlas","cell_specific_enrichment_validation"),
 "single_cell_spatial":("single_cell_dataset","spatial_dataset","tissue_and_cell_annotation"),
 "olink_biomarker":("Olink_discovery_cohort","independent_biomarker_cohort","clinical_covariates"),
 "proteomics_metabolomics":("proteomics_data","metabolomics_data","matched_samples_or_validated_integration"),
 "gwas_eur_eas":("European_GWAS","East_Asian_GWAS","ancestry_and_phenotype_harmonization"),
 "omics_independent_validation":("discovery_omics_dataset","independent_validation_dataset","endpoint_harmonization"),
 "biomarker_prognosis":("baseline_biomarker_measurement","longitudinal_outcomes","independent_prognostic_validation"),
 "drug_target_mr":("target_specific_genetic_instruments","disease_GWAS","colocalization_and_safety_review"),
}

def question_data(rows,original,records,allow_zero=True):
    result=C.defaultdict(dict)
    for row in rows:
        for alias in row["metrics"]:
            if not alias.startswith("question:"):continue
            m=alias.split(":",1)[1];code=row["code"]
            if m in result[code]:raise ValueError("duplicate question metric")
            value,quality=plan_count(row,original,records,allow_zero)
            result[code][m]={"count":value,"query_sha256":row["query_sha256"],"source":row["reconciliation_status"],"count_evidence_status":quality}
    expected={"recent_total"}|set(QUESTIONS)|{f"{q}_component_{i}" for q,terms in QUESTIONS.items() for i in range(1,len(terms)+1)}
    if any(set(v)!=expected for v in result.values()):raise ValueError("incomplete question inventory")
    return result

def question_row(code,q,data):
    row=data[code];names=["recent_total",q]+[f"{q}_component_{i}" for i in range(1,len(QUESTIONS[q])+1)]
    values=[row[m]["count"] for m in names]
    out={"code":code,"question":q,"recent_total":values[0],"observed":values[1],"components":values[2:],
         "metric_source":row[q],"component_sources":[row[x] for x in names[2:]],"validated_novelty":False}
    if any(x is None for x in values):return out|{"status":"hold_missing_or_warning"}
    total,n,*cs=values
    if min(values)<0 or n>min([total]+cs) or max(cs)>total or n<max(0,sum(cs)-(len(cs)-1)*total):
        return out|{"status":"hold_inconsistent_intersection"}
    if total==0 or cs[0]==0:return out|{"status":"hold_zero_denominator"}
    return out|{"status":"counts_consistent","rate_per_1000_recent":round(1000*n/total,6),
                "rate_per_1000_first_component":round(1000*n/cs[0],6)}

def evaluate(row,peers,by_code):
    if len(peers)<3:return {"status":"insufficient_peers","peers":peers,"expected":None,"ratio":None,"conditional_expected":None,"conditional_ratio":None}
    rates=[by_code[p]["observed"]/by_code[p]["recent_total"] for p in peers]
    cr=[by_code[p]["observed"]/by_code[p]["components"][0] for p in peers]
    expected=row["recent_total"]*statistics.median(rates)
    ce=row["components"][0]*statistics.median(cr)
    ratio=row["observed"]/expected if expected else None
    conditional=row["observed"]/ce if ce else None
    gap=expected>=10 and ratio is not None and ratio<=.25 and ce>=10 and conditional is not None and conditional<=.25 and sum(x>0 for x in rates)>=3
    return {"status":"candidate_gap" if gap else "no_screening_gap","peers":peers,
            "expected":round(expected,6),"ratio":round(ratio,6) if ratio is not None else None,
            "conditional_expected":round(ce,6),"conditional_ratio":round(conditional,6) if conditional is not None else None}

def analyze_questions(data,precision,labels):
    maturity={c:x for c in sorted(precision) if (x:=features(precision,c)) is not None}
    results=[]
    for q in QUESTIONS:
        by={code:question_row(code,q,data) for code in sorted(data)}
        eligible={c:r for c,r in by.items() if r["status"]=="counts_consistent" and c in maturity
                  and precision[c]["2021_2025"]["count"]==r["recent_total"]}
        for code,row in by.items():
            if row["status"]!="counts_consistent":results.append(row);continue
            if code not in eligible:results.append(row|{"status":"hold_maturity_or_denominator"});continue
            distances=[]
            for p in eligible:
                if p==code:continue
                ds=[abs(a-b) for a,b in zip(maturity[code],maturity[p])]
                if all(x<=cap for x,cap in zip(ds,CALIPERS)):
                    distances.append((math.sqrt(sum((x/cap)**2 for x,cap in zip(ds,CALIPERS))/4),p))
            ordered=[p for _,p in sorted(distances)]
            peers=ordered[:10];same=[p for p in ordered if labels[p]["chapter"]==labels[code]["chapter"]][:10]
            out=evaluate(row,peers,eligible);row.update(out)
            if out["status"]=="candidate_gap":
                row["same_chapter"]=evaluate(row,same,eligible)
                row["leave_one_out_all_supported"]=all(evaluate(row,[p for p in peers if p!=x],eligible)["status"]=="candidate_gap" for x in peers)
            results.append(row)
    gaps=sorted([r for r in results if r["status"]=="candidate_gap"],key=lambda r:(r["ratio"],r["code"],r["question"]))
    return {"summary":{"codes":len(data),"questions":len(QUESTIONS),"comparisons":len(results),
        "status_counts":dict(C.Counter(r["status"] for r in results)),
        "candidate_gaps":len(gaps),"same_chapter_supported":sum(r["same_chapter"]["status"]=="candidate_gap" for r in gaps),
        "leave_one_out_supported":sum(r["leave_one_out_all_supported"] for r in gaps),"validated_novelty":0},
        "candidate_gaps":gaps,"comparisons":results}

def priority_adapter(report):
    # Reuse the same exact-query, serial PMID scheduler for question candidates.
    return {"candidate_gaps":[r|{"technology":"question:"+r["question"]} for r in report["candidate_gaps"]]}

def build_registry(scope,coverage,index,records,technology,questions,dataset_registry):
    tech={(r["code"],r["technology"]):r for r in technology["comparisons"]}
    ques={(r["code"],r["question"]):r for r in questions["comparisons"]}
    coverage_by={r["code"]:r for r in coverage}
    by_query=C.defaultdict(set)
    for pmid,p in index.items():
        for l in p["links"]:
            if l.get("query_sha256"):by_query[(l["code"],l["query_sha256"])].add(pmid)
    datasets=C.defaultdict(list)
    for d in dataset_registry:datasets[(d["code"],d["technology"])].append(d)
    slots=[];candidates=[];chapters=C.defaultdict(C.Counter)
    for row in scope["codes"]:
        c=row["code"];special=row["track"]!="disease_mechanism_clinical"
        ch=chapters[row["chapter"]]
        ch["codes"]+=1;ch["technical_baseline_pass"]+=row["baseline_status"]=="technical_baseline_pass"
        ch["codes_with_sampled_pmids"]+=coverage_by[c]["sampled_pmids"]>0
        for family,names,screen in (("technology",TECH,tech),("question",QUESTIONS,ques)):
            for name in names:
                r=screen.get((c,name));status=r["status"] if r else (
                    "special_track_review" if special else "hold_mapping_scope_review" if row["scope_basis"]!="existing_provisional" else "hold_missing_or_warning")
                metric=r.get("metric_source") if r else None
                ids=by_query.get((c,metric["query_sha256"]),set()) if metric else set()
                conflict=bool(r and r.get("observed")==0 and ids)
                if r and r.get("observed")==0:ids=set()
                available=ids & set(records)
                abstracts={p for p in available if records[p].get("abstract_available")}
                d=datasets.get((c,name),[]) if family=="technology" else []
                slot={"code":c,"label":row["label"],"chapter":row["chapter"],"track":row["track"],"family":family,
                    "research_type":name,"baseline_status":row["baseline_status"],"screen_status":status,
                    "comparison_scope":r.get("comparison_scope","mapped_provisional") if r else None,
                    "observed":r.get("observed") if r else None,"expected":r.get("expected") if r else None,
                    "ratio":r.get("ratio") if r else None,"conditional_ratio":r.get("conditional_ratio") if r else None,
                    "exact_query_sha256":metric["query_sha256"] if metric else None,
                    "exact_query_pmids":len(ids),"abstract_available_exact_query_pmids":len(abstracts),
                    "count_evidence_status":metric.get("count_evidence_status") if metric else None,"zero_with_prior_sample_conflict":conflict,
                    "source_records":len(d),"mapping_validated":False,"validated_novelty":False}
                slots.append(slot);ch["research_slots"]+=1;ch["screened_slots"]+=status in {"no_screening_gap","candidate_gap"}
                if status=="candidate_gap":
                    ch["candidate_gaps"]+=1
                    same=r["same_chapter"]["status"]=="candidate_gap"
                    loo=r["leave_one_out_all_supported"]
                    # Missing evidence is a gate, not a low score or a claim of scientific novelty.
                    missing=["disease_mapping_review","biological_applicability_review","independent_dataset_verification","manual_paper_overlap_review"]
                    if not same:missing.append("same_chapter_peer_support")
                    if not abstracts:missing.append("related_literature_and_search_scope_review" if r.get("observed")==0 else "direct_abstract_review")
                    if conflict:missing.append("zero_count_prior_sample_conflict_review")
                    if not loo:missing.append("leave_one_out_sensitivity")
                    candidate=slot|{"same_chapter_supported":same,"leave_one_out_supported":loo,
                        "direct_pmids":sorted(ids,key=int),"direct_abstract_pmids":sorted(abstracts,key=int),
                        "dataset_ids":[x["id"] for x in d],
                        "required_dataset_roles":list(ROLES[name]) if family=="question" else ["discovery_dataset","independent_validation_dataset","phenotype_metadata"],
                        "remaining_gates":missing,"review_status":"exploratory_candidate_not_research_ready"}
                    candidates.append(candidate)
    candidates.sort(key=lambda r:(not r["same_chapter_supported"],not r["leave_one_out_supported"],not bool(r["abstract_available_exact_query_pmids"]),not bool(r["source_records"]),r["ratio"],r["code"],r["research_type"]))
    if len(slots)!=len(scope["codes"])*(len(TECH)+len(QUESTIONS)):raise ValueError("registry coverage mismatch")
    if len({(r["code"],r["family"],r["research_type"]) for r in slots})!=len(slots):raise ValueError("duplicate research slot")
    return {"summary":{"codes":len(scope["codes"]),"technology_slots":sum(r["family"]=="technology" for r in slots),
        "question_slots":sum(r["family"]=="question" for r in slots),
        "status_counts":dict(C.Counter(r["screen_status"] for r in slots)),
        "candidate_gaps":len(candidates),"same_chapter_supported":sum(r["same_chapter_supported"] for r in candidates),
        "candidates_with_direct_abstracts":sum(bool(r["direct_abstract_pmids"]) for r in candidates),
        "candidates_with_source_records":sum(bool(r["dataset_ids"]) for r in candidates),
        "research_ready":0,"validated_novelty":0},"slots":slots,"candidates":candidates,
        "chapter_progress":[{"chapter":k,**v} for k,v in sorted(chapters.items())]}
