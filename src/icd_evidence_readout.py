"""Offline analysis of uploaded ICD search and paper artifacts, including safe partial results."""
import argparse, collections as C, json, re
from pathlib import Path
from icd_checkpoint_collect import make_tasks,digest,restore,check_resume
from icd_staged_expansion import plan_rows,plan_hash,get_state
from icd_paper_corpus import archive_index,add_checkpoint,ARCHIVE,load_state,corpus_digest,hash_text,write
from icd_mapping_expansion import packet,historical,disposition
from icd_offline_batch import inputs,mapping,O
from icd_baseline_followup import keyed,read_json
from icd_precision_screen import queries
from icd_full_scope import SPECIAL_TRACKS
from icd_precision_gap_live import analyze,initial_data,expansion_data

BASE=("total","2016_2020","2021_2025","2026_ytd")
def diagnose(state):
    reason=state.get("stop","missing")
    message=str(state.get("source_error",""))
    http=re.search(r"\bHTTP Error (\d{3})\b",message)
    if reason not in {"source_stop","in_flight","source_reconciliation_required"}:
        category="no_paper_source_hold"
    elif state.get("source_diagnostic",{}).get("category") in {"efetch_empty_batch","efetch_duplicate_pmid","efetch_unrequested_pmid","efetch_large_partial_batch"}:category=state["source_diagnostic"]["category"]
    elif http:category="http_"+http.group(1)
    elif message=="incomplete or duplicate efetch":category="efetch_record_identity_or_completeness"
    elif message=="unexpected XML":category="unexpected_xml"
    elif message=="oversized efetch":category="response_size_limit"
    elif re.search(r"timed out|timeout",message,re.I):category="timeout"
    elif reason=="in_flight":category="interrupted_request"
    elif reason=="source_reconciliation_required":category="legacy_source_review"
    else:category="unclassified_source_error"
    diagnostic=state.get("source_diagnostic") or {}
    result={"paper_stop":reason,"category":category,
        "automatic_retry_allowed":reason not in {"source_stop","in_flight","source_reconciliation_required"},
        "failed_batch_ids":state.get("in_flight_pmids",[]),
        "requires_source_review":reason in {"source_stop","in_flight","source_reconciliation_required"}}
    if result["requires_source_review"]:
        ids=result["failed_batch_ids"]
        from icd_paper_corpus import batch_sha256
        if ids:
            try:result["request_batch_sha256"]=batch_sha256(ids)
            except ValueError:result["request_batch_sha256"]=None
        if http:result["http_status"]=int(http.group(1))
        for key in ("retry_after_present","response_prefix_sha256","response_prefix_bytes","response_prefix_truncated","source_body_category"):
            if key in diagnostic:result[key]=diagnostic[key]
    return result

def collection_diagnostic(baseline,expansion,paper,plans):
    """Preserve source holds even when paper index reconstruction succeeds."""
    held={"source_stop","in_flight","source_reconciliation_required"}
    stops={"baseline":baseline.get("stop"),"expansion":expansion.get("stop"),"paper":paper.get("stop")}
    diag={"stops":stops,"requires_source_review":any(v in held for v in stops.values()),"automatic_retry_allowed":not any(v in held for v in stops.values())}
    if stops["paper"] in held:diag["paper_hold"]=diagnose(paper)
    if stops["expansion"] in held:
        error=expansion.get("source_error") or {}
        h=expansion.get("in_flight_query_sha256")
        rows=[row for plan in plans if plan for row in plan if row.get("query_sha256")==h]
        category=error.get("error_category")
        if not category and error.get("http_status") is not None:category="http_"+str(error["http_status"])
        if not category and error.get("error")=="'count'":category="esearch_missing_count"
        diag["expansion_hold"]={"category":category or stops["expansion"],
            "scope":expansion.get("in_flight_scope"),"query_sha256":h,
            "code":rows[0]["code"] if len(rows)==1 else None,
            "metrics":rows[0].get("metrics",[]) if len(rows)==1 else [],
            "query_identity_matches":len(rows),"http_status":error.get("http_status"),
            "retry_after":error.get("retry_after"),"transient_retries":error.get("transient_retries",0),
            "response_sha256":error.get("response_sha256")}
    return diag

def cue_counts(records,field):
    return dict(C.Counter(x for r in records for x in set(r.get(field,[]))).most_common())

def review(index,records,manifest):
    by=C.defaultdict(set)
    for pmid,r in index.items():
        for link in r["links"]:by[link["code"]].add(pmid)
    labels=keyed(manifest["rows"])
    if not set(by)<=set(labels):raise ValueError("unknown ICD scope")
    rows=[]
    for code,r in sorted(labels.items()):
        ids=by[code];rs=[records[p] for p in sorted(ids & set(records))]
        evidence=[p["pmid"] for p in rs if p.get("abstract_available") and p.get("limitation_term_cues")]
        rows.append({"code":code,"label":r["label"],"chapter":r["chapter"],
            "track":SPECIAL_TRACKS[r["chapter"]] if r["non_disease_or_special"] else "disease_mechanism_clinical",
            "sampled_pmids":len(ids),"enriched_pmids":len(rs),
            "abstract_available":sum(p["abstract_available"] for p in rs),
            "method_cues":cue_counts(rs,"method_term_cues"),
            "abstract_mechanism_cues":cue_counts(rs,"abstract_mechanism_cues"),
            "limitation_cues":cue_counts(rs,"limitation_term_cues"),"limitation_candidate_pmids":evidence,
            "validated_disease_evidence":False,"validated_novelty":False})
    priority=[]
    for pmid,p in records.items():
        if p.get("abstract_available") and (p.get("limitation_term_cues") or p.get("abstract_mechanism_cues") or p.get("method_term_cues")):
            priority.append({"pmid":pmid,"source":p["source"],"title":p["title"],"codes":sorted({l["code"] for l in index[pmid]["links"]}),
                "methods":p["method_term_cues"],"mechanisms":p["abstract_mechanism_cues"],"limitations":p["limitation_term_cues"],
                "review_status":"manual_evidence_review_required","validated_novelty":False})
    priority.sort(key=lambda r:(-bool(r["limitations"]),-len(r["methods"]),-len(r["mechanisms"]),int(r["pmid"])))
    return rows,priority

def scope_plan(root,manifest,counts,queue,original_tasks,done,expanded,index_rows):
    plan,_,_,_=mapping(root,manifest,counts)
    lex=keyed(read_json(root/O/"icd-ontology-crosswalk/out/lexical/mesh_candidates.json")["rows"])
    ont=keyed(read_json(root/O/"icd-ontology-crosswalk/results/ontology_crosswalk.json")["rows"])
    ready=keyed(plan["rows"]);audit=keyed(queue);coverage=keyed(index_rows)
    hist=historical(root,manifest)
    known={(r["code"],r["query"]) for r in original_tasks}|{(r["code"],r["query"]) for r in expanded}
    response={(r["code"],r["query"]):r for r in done.values()}
    packets=[];drafts=[]
    for r in manifest["rows"]:
        code=r["code"]
        p=packet(r,lex[code],ont[code],ready.get(code),audit[code])
        has_draft=bool(p["literal_draft"])
        status="existing_224_plan" if code in ready else "held_literal_scope_review" if has_draft else "held_no_literal_scope"
        # Separate literal drafts from validated mappings and from live collection.
        # Special tracks receive only scoped discovery drafts, never automatic omics queries.
        if code not in ready and has_draft:
            for metric,q in queries({"query_base":p["literal_draft"]},manifest["snapshot_date"]).items():
                if metric not in BASE:continue
                k=(code,q);hits=hist.get(k,[]);prior=response.get(k)
                drafts.append({"code":code,"track":p["research_track"],"metric":metric,"query":q,"query_sha256":hash_text(q),
                    "archive_matches":hits,"known_checkpoint_query":k in known,
                    "checkpoint_status":prior["status"] if prior else None,
                    "reconciliation_status":disposition(hits,k in known),
                    "dispatch_status":"hold_pending_scope_and_source_review","validated_mapping":False})
        packets.append({"code":code,"label":p["label"],"chapter":p["chapter"],"track":p["research_track"],
            "status":status,"scope_flags":p["scope_flags"],"mapping_status":p["mapping_status"],
            "literal_draft":p["literal_draft"],"baseline_decision":p["baseline_decision"],
            "sampled_pmids":coverage[code]["sampled_pmids"],"enriched_pmids":coverage[code]["enriched_pmids"],
            "validated_mapping":False,"dispatch_authorized":False})
    if len(packets)!=2090 or len({(r["code"],r["query"]) for r in drafts})!=len(drafts):raise ValueError("scope coverage mismatch")
    return packets,drafts

def candidate_packets(gaps,index,records):
    """Attach actual sampled paper identities, never infer causal novelty from cues."""
    roles={
      "gwas":["discovery_GWAS_summary_statistics","independent_ancestry_matched_GWAS","phenotype_definition"],
      "mr":["exposure_instruments","outcome_GWAS","independent_replication_and_colocalization"],
      "single_cell":["disease_and_control_single_cell_expression","independent_cell_type_validation","tissue_metadata"],
      "spatial":["disease_and_control_spatial_expression","independent_tissue_validation","histology_annotation"],
      "transcriptomics":["disease_and_control_expression","independent_expression_cohort","clinical_covariates"],
      "proteomics":["discovery_protein_measurements","independent_proteomic_validation","platform_and_sample_metadata"],
      "metabolomics":["discovery_metabolite_measurements","independent_metabolomic_validation","platform_and_sample_metadata"],
      "multiomics":["matched_multimodal_discovery_cohort","independent_validation_cohort","sample_pairing_metadata"]}
    out=[]
    for g in gaps["candidate_gaps"]:
        code=g["code"];tech=g["technology"];metric="tech_"+tech
        linked=[];direct=[]
        for pmid,row in index.items():
            links=[x for x in row["links"] if x["code"]==code]
            if not links:continue
            linked.append(pmid)
            exact_hash=g.get("metric_source",{}).get("query_sha256")
            if g["observed"]!=0 and exact_hash and any(l.get("query_sha256")==exact_hash for l in links):direct.append(pmid)
        refs=[]
        for pmid in sorted(set(direct),key=lambda x:int(x)):
            p=records.get(pmid,{})
            refs.append({"pmid":pmid,"url":"https://pubmed.ncbi.nlm.nih.gov/"+pmid+"/",
                 "title":p.get("title"),"abstract_available":bool(p.get("abstract_available")),
                 "method_cues":p.get("method_term_cues",[]),"limitation_cues":p.get("limitation_term_cues",[]),
                 "evidence_status":"abstract_cue_review_required" if p.get("abstract_available") else "metadata_or_pmid_only"})
        out.append({"code":code,"label":g["label"],"technology":tech,"observed":g["observed"],
            "expected":g["expected"],"ratio":g["ratio"],"leave_one_out_supported":g["leave_one_out_all_supported"],
            "count_evidence_status":g.get("metric_source",{}).get("count_evidence_status"),"zero_hit_context_review_required":g["observed"]==0,
            "same_chapter_supported":g["same_chapter"]["status"]=="candidate_gap",
            "all_disease_linked_pmids":len(set(linked)),"exact_technology_query_pmids":len(refs),
            "enriched_exact_query_pmids":sum(r["pmid"] in records for r in refs),
            "abstract_available_exact_query_pmids":sum(r["abstract_available"] for r in refs),
            "exact_query_references":refs,"dataset_roles":[{"role":r,"status":"unverified"} for r in roles[tech]],
            "review_status":"hold_same_chapter_applicability_data_access_manual_paper_review",
            "validated_novelty":False})
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan",type=Path,required=True);p.add_argument("--checkpoint",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True);p.add_argument("--source-run",type=int,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    root=Path("migration/evidence")
    manifest,counts,_,queue=inputs(root)
    tasks=make_tasks(a.plan);h=digest(tasks);out=a.checkpoint
    c=read_json(out/"summary.json");done=restore(out/"checkpoint.jsonl",tasks,h);check_resume(c,tasks,h,done)
    e=read_json(out/"expansion/expansion_summary.json")
    expanded=plan_rows([json.loads(l) for l in (out/"expansion/query_reconciliation.jsonl").read_text().splitlines()])
    eh=plan_hash(expanded,h)
    if e["plan_sha256"]!=eh:raise ValueError("expansion plan mismatch")
    estate=get_state(out/"expansion/checkpoint.json",eh,expanded)
    if len(estate["records"])!=e["new_queries_returned"]:raise ValueError("expansion count mismatch")
    index=archive_index(read_json(ARCHIVE));add_checkpoint(index,done)
    legacy=corpus_digest(index,h)
    metrics={r["query_sha256"]:";".join(r["metrics"]) for r in expanded}
    add_checkpoint(index,{k:r|{"kind":"expansion","metric":metrics[k]} for k,r in estate["records"].items()})
    from icd_literal_collection import freeze,restore_plan,append_index,summary as literal_summary,analyze_pool,combine
    active_literal=restore_plan(out/"expansion",estate,tasks,expanded,h)
    if literal_summary(active_literal,estate)!=e.get("literal_extension",literal_summary(None,{})):
        raise ValueError("literal extension summary mismatch")
    append_index(index,active_literal,estate)
    from icd_repair_collection import restore as restore_repair,append_index as append_repair,summarize as repair_summary,freeze as freeze_repair,followup as repair_followup
    active_repair=restore_repair(estate,tasks,expanded,active_literal,h)
    if repair_summary(active_repair,estate)!=e.get("repair_discovery",repair_summary(None,{})):
        raise ValueError("repair summary mismatch")
    append_repair(index,active_repair,estate)
    from icd_atlas_collection import restore as restore_atlas,old_hashes,summarize as atlas_summary,append_index as append_atlas,phenotype_evidence
    active_atlas=restore_atlas(estate,h,old_hashes(tasks,expanded,active_literal,active_repair))
    if atlas_summary(active_atlas,estate)!=e.get("atlas_discovery",atlas_summary(None,{})):
        raise ValueError("atlas discovery summary mismatch")
    append_atlas(index,active_atlas,estate)
    from icd_subtype_collection import restore as restore_subtype,hashes as subtype_hashes,summarize as subtype_summary,append_index as append_subtype,evidence as subtype_evidence,groups as subtype_groups
    active_subtype=restore_subtype(estate,h,subtype_hashes(tasks,expanded,active_literal,active_repair,active_atlas))
    if subtype_summary(active_subtype,estate)!=e.get('subtype_discovery',subtype_summary(None,{})):
        raise ValueError('subtype discovery summary mismatch')
    append_subtype(index,active_subtype,estate)
    from icd_repair_followup_collection import restore as restore_followup,prior_hashes as followup_hashes,archive_hashes as followup_archive,summarize as followup_summary,append_index as append_followup,build as build_followup,activate as activate_followup
    fprior=followup_hashes(tasks,expanded,active_literal,active_repair,active_atlas,active_subtype)
    farchive=followup_archive(manifest) if active_repair else set()
    active_followup=restore_followup(estate,active_repair,fprior,farchive)
    if followup_summary(active_followup,active_repair,estate)!=e.get('repair_followup_discovery',followup_summary(None,None,{})):
        raise ValueError('repair followup summary mismatch')
    append_followup(index,active_followup,estate)
    from icd_coverage_collection import restore as restore_coverage,previous_hashes as coverage_hashes,summarize as coverage_summary,append_index as append_coverage
    active_coverage=restore_coverage(estate,active_subtype,expanded,manifest,coverage_hashes(fprior,active_followup),farchive)
    coverage_status=coverage_summary(active_coverage,estate,{(r["code"],r["query"]):r for r in done.values()})
    if coverage_status!=e.get("coverage_discovery",coverage_summary(None,{},{})):
        raise ValueError("coverage summary mismatch")
    append_coverage(index,active_coverage,estate)
    write(a.output/"coverage_discovery_summary.json",coverage_status)
    phenotype=phenotype_evidence(active_atlas,estate)
    write(a.output/"subphenotype_discovery_evidence.json",phenotype)
    ps=read_json(out/"paper_summary.json")
    state=load_state(out/"paper_checkpoint.json",hash_text(h+":"+eh),index,legacy)
    records=state["records"]
    typing_discovery=subtype_evidence(active_subtype,estate,records)
    write(a.output/'molecular_subtype_discovery_evidence.json',typing_discovery)
    stored={r["pmid"]:r for r in read_json(out/"paper_index.json")}
    if stored!=index or ps["unique_pmid_index"]!=len(index) or ps["paper_records_enriched"]!=len(records):raise ValueError("paper evidence mismatch")
    derived={r["pmid"]:r for r in read_json(out/"paper_derived_evidence.json")}
    if derived!=records:raise ValueError("derived paper records mismatch")
    rows,paper_priority=review(index,records,manifest)
    packets,drafts=scope_plan(root,manifest,counts,queue,tasks,done,expanded,rows)
    labels=keyed(manifest["rows"])
    gaps=analyze(initial_data(tasks,done),labels)
    candidates=candidate_packets(gaps,index,records)
    from icd_paper_priority import groups_from_gaps,choose_pending,progress as priority_progress
    original={(r["code"],r["query"]):r for r in done.values()}
    from icd_research_intelligence import question_data,analyze_questions,priority_adapter,build_registry
    from icd_paper_structure import summarize as summarize_structure
    precision=expansion_data(expanded,original,estate["records"])
    expanded_gaps=analyze(precision,labels)
    questions=analyze_questions(question_data(expanded,original,estate["records"]),precision,labels)
    # The expanded pool is the primary evolving candidate set. Pilot remains a separate reference.
    literal_tech,literal_questions=analyze_pool(active_literal,estate,labels)
    all_tech=combine(expanded_gaps,literal_tech)
    all_questions=combine(questions,literal_questions)
    candidates=candidate_packets(all_tech,index,records)
    from icd_query_evidence import audit as audit_query_quality
    query_quality=audit_query_quality(done,estate)
    strict_precision=expansion_data(expanded,original,estate["records"],allow_zero=False)
    strict_tech=analyze(strict_precision,labels)
    strict_questions=analyze_questions(question_data(expanded,original,estate["records"],allow_zero=False),strict_precision,labels)
    strict_literal_tech,strict_literal_questions=analyze_pool(active_literal,estate,labels,allow_zero=False)
    def compare_gaps(before,after,field):
        a={(r["code"],r[field]) for r in before["candidate_gaps"]};b={(r["code"],r[field]) for r in after["candidate_gaps"]}
        return {"strict_candidate_gaps":len(a),"corrected_candidate_gaps":len(b),"added":len(b-a),"removed":len(a-b),
                "new_zero_count_candidates":sum(r.get("observed")==0 for r in after["candidate_gaps"]),
                "strict_status_counts":before["summary"].get("status_counts",{}),"corrected_status_counts":after["summary"].get("status_counts",{})}
    query_quality["summary"]["sensitivity"]={"mapped_technology":compare_gaps(strict_tech,expanded_gaps,"technology"),
        "mapped_questions":compare_gaps(strict_questions,questions,"question"),"literal_technology":compare_gaps(strict_literal_tech,literal_tech,"technology"),
        "literal_questions":compare_gaps(strict_literal_questions,literal_questions,"question")}
    write(a.output/"query_count_evidence_review.json",query_quality)
    priority_groups=groups_from_gaps(index,gaps,expanded_gaps,priority_adapter(questions),literal_tech,priority_adapter(literal_questions))
    unresolved=state.get("unresolved_pmids",{})
    from icd_abstract_backfill import choose_incremental,pending_learning,progress as backfill_progress
    structure_holds=state.get("structure_review_pmids",{})
    from icd_paper_corpus import MAX_IDS
    carryover=state.get("learning_carryover_pmids",[])
    learning=pending_learning(index,records,unresolved,structure_holds,carryover)
    learning["last_batch"]=state.get("last_learning_batch")
    write(a.output/"pending_learning_queue.json",learning)
    next_ids,selection=choose_incremental(index,records,unresolved,structure_holds,priority_groups,limit=MAX_IDS,discovery_groups=subtype_groups(active_subtype,estate),carryover=carryover)
    backfill=backfill_progress(records,structure_holds)
    priority=priority_progress(priority_groups,records,unresolved)
    write(a.output/"candidate_priority_preview.json",{"progress":priority,"selection":selection,"next_pmids":next_ids,"groups":priority_groups})
    from icd_full_scope_reuse import build_scope_review
    from icd_dataset_feasibility import join as dataset_join
    scope=build_scope_review(packets,drafts,done,expanded,estate["records"])
    from icd_literal_scope_plan import build_plan as literal_plan
    literal=literal_plan(manifest,scope,packets,historical(root,manifest),tasks,done,expanded,estate["records"])
    write(a.output/"additional_literal_scope_plan.json",literal)
    from icd_scope_repair_review import run as repair_review
    from icd_mechanism_evidence import special_registry,mechanism_registry
    repair=repair_review(root,manifest,scope,literal,tasks,done,expanded,active_literal,estate["records"],estate.get("literal_records",{}))
    special=special_registry(manifest,scope,rows)
    mechanisms=mechanism_registry(manifest,index,records)
    write(a.output/"scope_repair_evidence_review.json",repair)
    write(a.output/"special_scope_research_questions.json",special)
    write(a.output/"mechanism_abstract_evidence_registry.json",mechanisms)
    frozen_preview=active_literal if active_literal is not None else freeze(root,tasks,done,expanded,h) if len(done)==882 else None
    literal_collection=literal_summary(frozen_preview,estate)
    literal_collection["active"]=active_literal is not None
    repair_preview=active_repair if active_repair is not None else freeze_repair(root,tasks,done,expanded,frozen_preview,h) if frozen_preview is not None else None
    repair_collection=repair_summary(repair_preview,estate)
    repair_collection["active"]=active_repair is not None
    known_hashes={hash_text(r["query"]) for r in tasks}|{r["query_sha256"] for r in expanded+(frozen_preview["rows"] if frozen_preview else [])}
    followup=repair_followup(active_repair,estate,known_hashes,{hash_text(q) for _,q in historical(root,manifest)},index,records)
    write(a.output/"repair_collection_readiness.json",repair_collection)
    write(a.output/"repair_discovery_plan.json",repair_preview)
    preview_followup=active_followup or (build_followup(active_repair,fprior,farchive) if active_repair and active_subtype else None)
    fsummary=followup_summary(preview_followup,active_repair,estate)
    fsummary["active"]=active_followup is not None
    write(a.output/"repair_followup_activation_preview.json",{"summary":fsummary,"plan":preview_followup})
    write(a.output/"repair_held_followup.json",followup)
    write(a.output/"literal_extension_readiness.json",literal_collection)
    write(a.output/"literal_technology_gap_review.json",literal_tech)
    write(a.output/"literal_question_gap_review.json",literal_questions)
    dataset_registry=read_json(Path("research/icd/public_dataset_registry.json"))
    datasets=dataset_join(candidates,dataset_registry)
    intelligence=build_registry(scope,rows,index,records,all_tech,all_questions,dataset_registry)
    knowledge=summarize_structure(index,records)
    from icd_molecular_subtype import registry as subtype_registry
    subtype=subtype_registry(manifest,index,records,phenotype)
    write(a.output/"molecular_subtype_evidence.json",subtype)
    from icd_subtype_research import build as subtype_research,load_features
    subtype_detail=subtype_research(manifest,packets,subtype,load_features(),subtype_hashes(tasks,expanded,active_literal,active_repair,active_atlas)|{r['query_sha256'] for r in active_subtype['rows']} if active_subtype else subtype_hashes(tasks,expanded,active_literal,active_repair,active_atlas))
    write(a.output/"molecular_subtype_research.json",subtype_detail)
    from icd_disease_scope_review import build as scope_review
    scope_detail=scope_review(manifest,index,records,subtype,subtype_detail,mechanisms)
    write(a.output/"disease_scope_and_subtype_study_review.json",scope_detail)
    from icd_research_transfer import build as transfer_dossiers
    transfers=transfer_dossiers(all_tech,all_questions,intelligence,index,records,scope_detail,dataset_registry,a.source_run)
    write(a.output/"research_transfer_dossiers.json",transfers)
    write(a.output/"all_icd_research_intelligence.json",intelligence)
    write(a.output/"question_gap_review.json",questions)
    write(a.output/"paper_knowledge_registry.json",knowledge)
    write(a.output/"full_scope_exact_reuse_review.json",scope)
    write(a.output/"candidate_dataset_feasibility.json",datasets)
    write(a.output/"research_candidate_review.json",candidates)
    write(a.output/"precision_gap_review.json",gaps)
    write(a.output/"icd_evidence_review.json",rows)
    write(a.output/"paper_priority_review.json",paper_priority)
    write(a.output/"full_scope_collection_registry.json",packets)
    with (a.output/"held_full_scope_baseline_queries.jsonl").open("w",encoding="utf-8") as f:
        for r in drafts:f.write(json.dumps(r,ensure_ascii=False)+"\n")
    rs=list(records.values())
    source_diag=collection_diagnostic(c,estate,state,[expanded]+[p.get("rows",[]) for p in (active_literal,active_repair,active_atlas,active_subtype,active_followup,active_coverage) if p])
    write(a.output/"collection_source_diagnostic.json",source_diag)
    print("ICD_COLLECTION_SOURCE_DIAGNOSTIC",json.dumps(source_diag),flush=True)
    report={"source_run":a.source_run,"new_pubmed_requests":0,"source_diagnostic":diagnose(state),"collection_source_diagnostic":source_diag,
        "initial_responses":len(done),"initial_clean":c["clean"],"initial_warnings":c["warnings"],
        "initial_remaining":c["remaining"],"incremental_learning_queue":learning["summary"],"last_learning_batch":learning["last_batch"],"unique_pmids":len(index),"linked_codes":sum(r["sampled_pmids"]>0 for r in rows),
        "enriched_records":len(records),"unresolved_pmids":len(state.get("unresolved_pmids",{})),"abstracts_available":sum(r["abstract_available"] for r in rs),
        "mechanism_cue_records":sum(bool(r["abstract_mechanism_cues"]) for r in rs),
        "limitation_cue_records":sum(bool(r["limitation_term_cues"]) for r in rs),
        "method_cues":cue_counts(rs,"method_term_cues"),"mechanism_cues":cue_counts(rs,"abstract_mechanism_cues"),
        "limitation_cues":cue_counts(rs,"limitation_term_cues"),"priority_paper_candidates":len(paper_priority),
        "priority_scope_counts":dict(C.Counter(r["status"] for r in packets)),
        "held_baseline_queries":len(drafts),"draft_reconciliation_counts":dict(C.Counter(r["reconciliation_status"] for r in drafts)),
        "held_special_queries":sum(r["track"]!="disease_mechanism_clinical" for r in drafts),
        "precision_gap_candidates":gaps["summary"]["candidate_gaps"],"full_scope_exact_reuse":scope["summary"],"dataset_feasibility":datasets["summary"],
        "query_count_evidence":query_quality["summary"],"research_intelligence":intelligence["summary"],"additional_literal_scope_plan":literal["summary"],"scope_repair_review":repair["summary"],"atlas_discovery":atlas_summary(active_atlas,estate),"subphenotype_evidence":phenotype["summary"],"repair_discovery_collection":repair_collection,"repair_followup":followup["summary"],"repair_followup_activation":fsummary,"disease_scope_review":scope_detail["summary"],"special_scope_research":special["summary"],"mechanism_evidence":mechanisms["summary"],"molecular_subtype_evidence":subtype["summary"],"molecular_subtype_research":subtype_detail["summary"],"subtype_discovery_collection":subtype_summary(active_subtype,estate),"subtype_discovery_evidence":typing_discovery["summary"],"literal_extension_collection":literal_collection,"literal_technology_gap_review":literal_tech["summary"],"literal_question_gap_review":literal_questions["summary"],"abstract_backfill":backfill,"question_gap_review":questions["summary"],"paper_knowledge":knowledge["summary"],"expanded_technology_gap_candidates":expanded_gaps["summary"]["candidate_gaps"],"candidate_review_packets":len(candidates),"candidate_priority":priority,"candidate_priority_next_selection":selection,
        "candidates_with_exact_query_abstracts":sum(x["abstract_available_exact_query_pmids"]>0 for x in candidates),
        "candidate_dataset_roles":sum(len(x["dataset_roles"]) for x in candidates),
        "research_transfer_dossiers":transfers["summary"],"validated_novelty":0,"validated_mappings":0}
    if a.source_run==48952508101:
        assert (report["initial_responses"],report["unique_pmids"],report["linked_codes"],report["enriched_records"],report["abstracts_available"])==(634,2973,69,220,127)
    from icd_learning_growth import snapshot
    learning=snapshot(a.source_run,index,records,scope_detail,intelligence,transfers,subtype)
    write(a.output/"learning_snapshot.json",learning)
    write(a.output/"summary.json",report)
    print("ICD_EVIDENCE_READOUT",json.dumps(report,ensure_ascii=False))
    print("ICD_RESEARCH_TRANSFER",json.dumps({"summary":transfers["summary"],"candidates":[
        {k:r[k] for k in ("code","research_type","observed","expected","same_chapter_status","target_scope_anchored_abstracts","donor_method_review_leads","remaining_gates")}
        for r in transfers["dossiers"]]},ensure_ascii=False))
    print("ICD_RESEARCH_CANDIDATE_REVIEW",json.dumps([{k:v for k,v in r.items() if k not in {"exact_query_references","dataset_roles"}} for r in candidates],ensure_ascii=False))
if __name__=="__main__":main()
