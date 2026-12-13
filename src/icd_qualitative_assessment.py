"""Purpose-specific evidence triage, not automated scientific appraisal or novelty validation."""
import argparse, collections as C, hashlib, json
from pathlib import Path
from icd_deep_digest import ANCHORS, excluded_scope

VERSION=1
CORE={"gwas","mr","proteomics","metabolomics","single_cell","spatial","transcriptomics","multiomics","coloc","eqtl","pqtl","olink"}
INTEGRITY={"Retracted Publication","Retraction of Publication","Expression of Concern"}
REQUIREMENTS={
 "target_overlap":("phenotype_scope","population_and_design","assay_and_specimen","effects_and_uncertainty","prior_study_overlap"),
 "donor_method":("phenotype_scope","population_and_design","assay_and_specimen","method_reproducibility","transfer_applicability"),
 "context_mechanism":("phenotype_scope","assay_and_specimen","mechanism_evidence","effects_and_uncertainty"),
 "molecular_subtype":("phenotype_scope","subtype_definition","population_and_design","assay_and_specimen","independent_validation"),
 "mechanism_outcome":("phenotype_scope","mechanism_evidence","effects_and_uncertainty","population_and_design","assay_and_specimen"),
 "molecular_method":("phenotype_scope","assay_and_specimen","method_reproducibility","population_and_design","independent_validation"),
 "negative_or_mixed_result":("phenotype_scope","effects_and_uncertainty","direction_and_context","statistical_power"),
 "limitations":("phenotype_scope","limitations_and_bias","prior_study_overlap"),
 "dataset_reference":("phenotype_scope","dataset_access_and_labels","cohort_independence","method_reproducibility"),
 "selected_source_followup":("phenotype_scope","population_and_design","effects_and_uncertainty","limitations_and_bias"),
 "synthesis_or_guideline":("phenotype_scope","review_methods_and_overlap","limitations_and_bias"),
 "case_evidence":("phenotype_scope","population_and_design","limitations_and_bias"),
 "protocol_only":("phenotype_scope","protocol_vs_reported_results"),
 "scope_uncertain":("phenotype_scope",),
 "integrity_notice":("publication_integrity",),
 "study_appraisal":("phenotype_scope","population_and_design","effects_and_uncertainty","limitations_and_bias"),
}
DOMAINS={
 "disease_definition":("phenotype_scope",),
 "molecular_subtype":("subtype_definition","independent_validation"),
 "pathogenesis":("mechanism_evidence","effects_and_uncertainty"),
 "molecular_network":("mechanism_evidence","assay_and_specimen","direction_and_context"),
 "methodology":("method_reproducibility","population_and_design","assay_and_specimen"),
 "cross_disease_relationship":("transfer_applicability","cohort_independence"),
 "unresolved_questions":("limitations_and_bias","prior_study_overlap"),
 "research_opportunity":("dataset_access_and_labels","prior_study_overlap","independent_validation"),
}
def read(p):
    return json.loads(p.read_text(encoding="utf-8"))
def sha(o):
    return hashlib.sha256(json.dumps(o,sort_keys=True,ensure_ascii=False,separators=(",",":")).encode()).hexdigest()
def keyed(rows,fn):
    out={}
    for r in rows:
        k=fn(r)
        if k in out:raise ValueError("duplicate identity: "+str(k))
        out[k]=r
    return out
def write(p,o):
    p.write_text(json.dumps(o,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
def jsonl(p,rows):
    with p.open("w",encoding="utf-8",newline="\n") as f:
        for r in rows:f.write(json.dumps(r,ensure_ascii=False,separators=(",",":"))+"\n")
def refs(c):
    for field,role in (("target_exact_anchored_abstract_references","target_overlap"),
                       ("target_exact_unresolved_references","target_overlap"),
                       ("target_context_anchored_abstract_references","context_mechanism")):
        for r in c.get(field,[]):yield r["pmid"],c["code"],role
    for r in c.get("donor_method_review_references",[]):yield r["reference"]["pmid"],r["donor_code"],"donor_method"

def review_domains(appraisal,identity,required):
    """A current, explicitly human-recorded appraisal is not an inferred full-text review."""
    if appraisal is None:return "not_recorded",{},None
    if appraisal.get("assessment_identity_sha256")!=identity:return "stale_reassessment_required",{},None
    if appraisal.get("review_level") not in {"selected_sections","full_text_and_relevant_supplements"}:
        raise ValueError("invalid appraisal review level")
    if not isinstance(appraisal.get("reviewer_rationale"),str) or not appraisal["reviewer_rationale"].strip():
        raise ValueError("missing reviewer rationale")
    findings=appraisal.get("domain_findings",{})
    if not set(findings)<=set(required):raise ValueError("unexpected appraisal domain")
    for k,v in findings.items():
        if v.get("status") not in {"supported_for_declared_use","not_applicable","unresolved","contradicted","access_blocked"}:
            raise ValueError("invalid appraisal domain status")
        if not all(isinstance(v.get(x),str) and v[x].strip() for x in ("source_url","locator","rationale")):
            raise ValueError("missing traceable appraisal evidence")
        if not v["source_url"].startswith("https://"):raise ValueError("invalid appraisal source")
    closed={k for k,v in findings.items() if v["status"] in {"supported_for_declared_use","not_applicable"}}
    # Selected sections never certify an entire full-text appraisal.
    status=("declared_use_appraised" if appraisal["review_level"]=="full_text_and_relevant_supplements" and set(required)<=closed and required and findings.get("phenotype_scope",{}).get("status")=="supported_for_declared_use" else "additional_evidence_required")
    if any(v["status"]=="access_blocked" for v in findings.values()):status="access_blocked"
    if any(v["status"]=="contradicted" for v in findings.values()):status="conflicting_evidence_review_required"
    return status,findings,appraisal["review_level"]

INTRINSIC_SOURCE_DOMAINS={"phenotype_scope","population_and_design","assay_and_specimen","subtype_definition","limitations_and_bias"}

def source_observations(app,source_sha,scope,exclusion,integrity_hold=False):
    # Context changes reopen the appraisal. Preserve independently recorded
    # source facts only with exact source/scope binding, not as current support.
    if not app or "source_observation_binding" not in app:return {}
    binding=app["source_observation_binding"]
    if (integrity_hold or exclusion or binding.get("source_evidence_sha256")!=source_sha or
        binding.get("scope_status")!=scope or binding.get("scope_exclusion")!=exclusion):return {}
    domains=binding.get("domains",[])
    if len(set(domains))!=len(domains) or not set(domains)<=INTRINSIC_SOURCE_DOMAINS:
        raise ValueError("invalid source observation domains")
    out={}
    for d in domains:
        v=app.get("domain_findings",{}).get(d,{})
        if v.get("status")!="supported_for_declared_use" or not all(isinstance(v.get(k),str) and v[k].strip() for k in ("source_url","locator","rationale")) or not v["source_url"].startswith("https://"):
            raise ValueError("invalid source observation provenance")
        out[d]={"status":"source_fact_recorded_not_current_use_appraisal","source_url":v["source_url"],"locator":v["locator"],"rationale":v["rationale"],"recorded_assessment_identity_sha256":app["assessment_identity_sha256"]}
    return out

def build(digest,deep,appraisal_registry,feasibility=None):
    base=read(digest/"summary.json"); ds=read(deep/"summary.json")
    if ds["source_run"]!=base["source_run"]:raise ValueError("snapshot mismatch")
    with (digest/"paper_digests.jsonl").open(encoding="utf-8") as f:
        papers=keyed((json.loads(l) for l in f),lambda r:r["pmid"])
    cats=keyed(read(digest/"category_digests.json"),lambda r:r["code"])
    candidates=keyed(read(digest/"candidate_digests.json"),lambda r:(r["code"],r["research_type"]))
    reviews=keyed(read(deep/"reviewed_studies.json"),lambda r:r["pmid"])
    queue=keyed(read(deep/"source_review_queue.json"),lambda r:r["pmid"])
    if len(papers)!=base["unique_pmids"] or len(cats)!=base["categories_total"] or len(candidates)!=base["candidate_digests"]:
        raise ValueError("digest cardinality mismatch")
    appraisals=keyed(appraisal_registry["appraisals"],lambda r:(r["pmid"],r["code"]))
    if appraisal_registry.get("version")!=1:raise ValueError("unrecognized appraisal registry")
    # Role assignment uses ALL references provided by the candidate dossiers,
    # not the capped examples in the legacy review queue. No selection quota.
    roles=C.defaultdict(lambda:C.defaultdict(set)); candidate_ids=C.defaultdict(set)
    candidate_context=C.defaultdict(list); prior_overlap=C.defaultdict(set)
    for (c,t),r in sorted(candidates.items()):
        ident=sha(r)
        candidate_context[c].append(ident)
        for p,code,role in refs(r):
            if p not in papers or code not in cats or code not in papers[p]["scope_status_by_code"]:raise ValueError("candidate reference not in scope digest")
            roles[p,code][role].add(c+"/"+t)
            candidate_ids[p,code].add(ident)
    # Deep comparisons are qualitative review leads, not evidence of transfer.
    # Include all context and donor references; do not select only the top three.
    for lead in read(deep/"candidate_method_transfer_review.json"):
        ck=(lead["target_code"],lead["research_type"])
        if ck not in candidates:raise ValueError("unknown transfer candidate")
        ident=sha(candidates[ck])
        label="/".join(ck)
        for code,ps,role in ((lead["target_code"],lead["target_context_pmids"],"context_mechanism"),
                              (lead["donor_code"],lead["donor_exact_query_pmids"],"donor_method")):
            for p in ps:
                if p not in papers or code not in papers[p]["scope_status_by_code"]:raise ValueError("transfer scope missing")
                roles[p,code][role].add(label)
                candidate_ids[p,code].add(ident)
    if feasibility is not None:
        fr=read(feasibility/"summary.json")
        if fr["source_run"]!=base["source_run"]:raise ValueError("feasibility snapshot mismatch")
        for r in read(feasibility/"candidate_feasibility_reviews.json"):
            if not r.get("review"):continue
            candidate_context[r["code"]].append(sha(r))
            for x in r["review"].get("prior_studies",[]):
                p=x["id"]
                if p in papers and r["code"] in papers[p]["scope_status_by_code"]:
                    prior_overlap[p,r["code"]].add(r["code"]+"/"+r["research_type"])
    # Context identities ensure new/changed papers, scope reviews, or candidate
    # evidence reopen earlier assessments, rather than counting them as final.
    cat_pmids=C.defaultdict(list)
    for p,r in papers.items():
        for code,status in r["scope_status_by_code"].items():
            if code not in cats:raise ValueError("unknown linked category")
            cat_pmids[code].append((p,r["source_evidence_sha256"],status,sha(reviews[p]) if p in reviews else None))
    contexts={c:sha({"papers":sorted(cat_pmids[c]),"candidate_dossiers":sorted(candidate_context[c])}) for c in cats}
    by=C.defaultdict(list); all_rows=[]; pair_rows=[]; review_tasks=[]; used=set()
    # Primary action is for operational routing only, never a paper score.
    precedence=("integrity_review_hold","conflicting_evidence_review_required","source_access_blocked",
        "full_text_evidence_required","source_access_review_required","metadata_or_structure_required",
        "scope_review_required","scope_reassessment_required","metadata_only_scope_triage",
        "declared_use_appraised","screening_context_only","excluded_from_direct_evidence")
    for p,r in sorted(papers.items(),key=lambda kv:int(kv[0])):
        rev=reviews.get(p) or {}
        pub=set(r.get("publication_types",[])); methods=set(r.get("method_cues",[]))&CORE
        designs=set(r.get("design_cues",[])); outcomes=r.get("outcome_cues",[])
        mechanisms=r.get("mechanism_cues",[]); typing=bool(r.get("subtype_axis_cues") or r.get("study_local_cluster_labels"))
        direction=set(r.get("result_direction_cues",[]))
        significant_method=bool(methods or designs&{"gwas","mendelian_randomization","single_cell","spatial"})
        model=bool(designs&{"animal_model","in_vitro"})
        paper_pairs=[]
        for code,scope in sorted(r["scope_status_by_code"].items()):
            rel=roles[p,code]
            # A curated exclusion is purpose-specific; never exclude other
            # disease links merely because this phenotype is not equivalent.
            exclusion=excluded_scope(rev,code)
            anchored=scope in ANCHORS
            reason={k:sorted(v) for k,v in rel.items()}
            if prior_overlap[p,code]:reason.setdefault("target_overlap",[]).extend(sorted(prior_overlap[p,code]))
            if rev and code in rev.get("target_codes",[]):reason["selected_source_followup"]=["curated partial source review"]
            if rev and (rev.get("dataset") or rev.get("dataset_candidates")) and code in rev.get("target_codes",[]):reason["dataset_reference"]=["source review records dataset reference; access not inferred"]
            if pub&INTEGRITY:reason["integrity_notice"]=sorted(pub&INTEGRITY)
            if not exclusion and (anchored or rel or prior_overlap[p,code]):
                if typing:reason["molecular_subtype"]=["study-local classification cues; not established patient subtypes"]
                if mechanisms and (outcomes or designs or direction):reason["mechanism_outcome"]=["mechanism and design/outcome/direction cues; relation unverified"]
                if significant_method:reason["molecular_method"]=sorted(methods|designs&{"gwas","mendelian_randomization","single_cell","spatial"})
                if "null" in direction or {"increase","decrease"}<=direction:
                    reason["negative_or_mixed_result"]=["direction terms need claim-level context; no contradiction inferred"]
                if r.get("limitation_cues"):reason["limitations"]=list(r["limitation_cues"])
                if pub&{"Systematic Review","Meta-Analysis","Practice Guideline","Consensus Statement","Scoping Review"}:
                    reason["synthesis_or_guideline"]=sorted(pub&{"Systematic Review","Meta-Analysis","Practice Guideline","Consensus Statement","Scoping Review"})
                if "Case Reports" in pub and (typing or mechanisms or outcomes or rel):
                    reason["case_evidence"]=["case study may inform phenotype or rare observation; not population inference"]
                if "Clinical Trial Protocol" in pub:reason["protocol_only"]=["planned study; outcomes not established"]
            if not anchored and not exclusion and (reason or typing or significant_method or mechanisms or outcomes):
                reason["scope_uncertain"]=[scope]
            if exclusion=="protocol_without_reported_outcome":reason["protocol_only"]=[exclusion]
            if exclusion: # retain the reference but not as direct outcome/mechanism evidence
                reason={"scope_uncertain":[exclusion],**({"protocol_only":[exclusion]} if exclusion=="protocol_without_reported_outcome" else {}),**({"integrity_notice":reason["integrity_notice"]} if "integrity_notice" in reason else {})}
            requirements=sorted({d for k in reason for d in REQUIREMENTS[k]})
            identity=sha({"policy_version":VERSION,"pmid":p,"code":code,"paper":r["source_evidence_sha256"],"context":contexts[code],"candidate_refs":sorted(candidate_ids[p,code]),"scope_exclusion":exclusion,"reason":reason})
            app=appraisals.get((p,code))
            astatus,findings,level=review_domains(app,identity,requirements)
            observations=source_observations(app,r["source_evidence_sha256"],scope,exclusion,"integrity_notice" in reason)
            if app:used.add((p,code))
            missing=sorted(set(requirements)-{k for k,v in findings.items() if v["status"] in {"supported_for_declared_use","not_applicable"}})
            if "integrity_notice" in reason:route="integrity_review_hold"
            elif exclusion:route="excluded_from_direct_evidence"
            elif astatus=="conflicting_evidence_review_required":route=astatus
            elif astatus=="access_blocked":route="source_access_blocked"
            elif astatus=="declared_use_appraised":route=astatus
            elif astatus=="stale_reassessment_required" and not reason:route="scope_reassessment_required"
            elif r["status"] in {"metadata_pending","abstract_structure_pending"}:route="metadata_or_structure_required"
            elif r["status"]=="metadata_no_abstract":
                route="source_access_review_required" if reason else "metadata_only_scope_triage"
            elif reason and not anchored and set(reason)=={"scope_uncertain"}:route="scope_review_required"
            elif reason:route="full_text_evidence_required"
            else:route="screening_context_only"
            row={"pmid":p,"code":code,"track":cats[code]["track"],"scope_status":scope,
                "route":route,"reasons":reason,"required_evidence_domains":requirements,"unresolved_evidence_domains":missing,
                "scope_exclusion":exclusion,"selected_source_review_present":bool(rev),"appraisal_status":astatus,
                "appraisal_level":level,"assessment_identity_sha256":identity,"category_context_sha256":contexts[code],
                "source_evidence_sha256":r["source_evidence_sha256"],"domain_findings":findings,"reusable_source_observations":observations,
                "evidence_sufficient_for_declared_use":route=="declared_use_appraised","validated_novelty":False}
            pair_rows.append(row);by[code].append(row);paper_pairs.append(row)
        if not paper_pairs:raise ValueError("paper has no category scope")
        routes=sorted({x["route"] for x in paper_pairs})
        if p in queue and not rev and not any(x["reasons"] for x in paper_pairs):
            raise ValueError("legacy priority paper lost reason routing: "+p+" "+str(queue[p]))
        row={"pmid":p,"title":r.get("title"),"source":r["source"],"status":r["status"],
            "source_evidence_sha256":r["source_evidence_sha256"],"scope_routes":{x["code"]:x["route"] for x in paper_pairs},
            "routes":routes,"primary_action":next(x for x in precedence if x in routes),"source_review_level":"selected_sections" if rev else "none",
            "model_cue_only":model,"publication_types":sorted(pub),
            "full_text_review_record_present":any(x["appraisal_level"]=="full_text_and_relevant_supplements" for x in paper_pairs),
            "validated_novelty":False}
        all_rows.append(row)
        for x in paper_pairs:
            if x["route"] not in {"screening_context_only","declared_use_appraised","excluded_from_direct_evidence"}:
                review_tasks.append({k:x[k] for k in ("pmid","code","route","reasons","unresolved_evidence_domains","assessment_identity_sha256","appraisal_status","reusable_source_observations")})
    # Domain-level knowledge maps do not use PMID counts as adequacy criteria.
    # No completed disease mechanism from counts or co-occurrence. Special
    # categories have their own scope, not automatic disease equivalence.
    knowledge=[]
    for c,cat in sorted(cats.items()):
        rr=by[c]; direct=[x for x in rr if not x["scope_exclusion"] and x["scope_status"] in ANCHORS and x["route"]!="integrity_review_hold"]
        fields={}
        for domain,requirements in DOMAINS.items():
            needed=[x for x in direct if set(x["required_evidence_domains"])&set(requirements)]
            supportive=[x for x in needed if x["evidence_sufficient_for_declared_use"] and all(k in x["domain_findings"] and x["domain_findings"][k]["status"]=="supported_for_declared_use" for k in requirements)]
            conflict=any(any(v["status"]=="contradicted" for k,v in x["domain_findings"].items() if k in requirements) for x in needed)
            if cat["track"]!="disease_mechanism_clinical":status="special_track_separate_question_required"
            elif conflict:status="conflicting_evidence_review_required"
            elif not rr:status="no_sampled_evidence"
            elif not direct:status="phenotype_scope_unresolved"
            elif not needed:status="domain_evidence_not_identified"
            elif all(x["route"]=="declared_use_appraised" for x in needed) and supportive:status="study_level_appraisals_available_synthesis_required"
            elif supportive:status="partial_study_appraisals_more_evidence_required"
            else:status="source_appraisal_required"
            fields[domain]={"status":status,"required_domains":list(requirements),"supporting_appraisal_pmids":sorted({x["pmid"] for x in supportive},key=int),
                "source_review_candidate_pmids":sorted({x["pmid"] for x in needed},key=int),"adequacy_validated":False}
        knowledge.append({"code":c,"label":cat["label"],"track":cat["track"],"context_sha256":contexts[c],
            "domain_assessments":fields,"knowledge_complete":False})
    # Candidate level remains open; do not declare novelty even when every
    # currently identified article was appraised.
    cp=[]
    pair_index={(x["pmid"],x["code"]):x for x in pair_rows}
    for (c,t),r in sorted(candidates.items()):
        refkeys={(p,code) for p,code,_ in refs(r)}
        required=[pair_index[k] for k in sorted(refkeys) if k in pair_index]
        cp.append({"code":c,"research_type":t,"question":r.get("research_question_template"),"candidate_identity_sha256":sha(r),
            "evidence_context_sha256":contexts[c],"direct_reference_scope_rows":len(required),
            "unresolved_reference_scope_rows":sum(x["route"] not in {"declared_use_appraised","excluded_from_direct_evidence"} for x in required),
            "remaining_gates":r.get("remaining_gates",[]),"review_status":"question_level_evidence_synthesis_required",
            "research_ready":False,"validated_novelty":False})
    counts=C.Counter(x["route"] for x in pair_rows)
    active=[x for x in pair_rows if x["appraisal_level"] is not None]
    findings=C.Counter(v["status"] for x in active for v in x["domain_findings"].values())
    # Distinguish actual, source-located partial evidence from mere triage.
    # Keep the recorded partial findings available without marking all review complete.
    report_counts={"recorded_appraisal_scope_rows":len(active),
        "recorded_appraisal_unique_pmids":len({x["pmid"] for x in active}),
        "selected_section_appraisal_scope_rows":sum(x["appraisal_level"]=="selected_sections" for x in active),
        "recorded_domain_findings":sum(findings.values()),
        "recorded_domain_finding_status_counts":dict(findings),
        "recorded_appraisal_unresolved_domain_rows":sum(len(x["unresolved_evidence_domains"]) for x in active)}

    report_counts.update({"source_observation_scope_rows":sum(bool(x["reusable_source_observations"]) for x in pair_rows),
        "source_observation_count":sum(len(x["reusable_source_observations"]) for x in pair_rows),
        "stale_scope_rows_with_reusable_source_observations":sum(x["appraisal_status"]=="stale_reassessment_required" and bool(x["reusable_source_observations"]) for x in pair_rows)})
    report={**report_counts,"policy_version":VERSION,"source_run":base["source_run"],"paper_inventory":len(all_rows),"scope_assessment_rows":len(pair_rows),
        "category_knowledge_maps":len(knowledge),"research_candidate_maps":len(cp),"scope_route_counts":dict(counts),
        "unique_pmids_by_route":dict(C.Counter(route for r in all_rows for route in r["routes"])),
        "primary_action_counts":dict(C.Counter(r["primary_action"] for r in all_rows)),
        "reason_scope_counts":dict(C.Counter(k for x in pair_rows for k in x["reasons"])),
        "full_text_reason_unique_pmids":{k:len({x["pmid"] for x in pair_rows if x["route"]=="full_text_evidence_required" and k in x["reasons"]}) for k in REQUIREMENTS if any(x["route"]=="full_text_evidence_required" and k in x["reasons"] for x in pair_rows)},
        "open_review_tasks":len(review_tasks),"open_review_unique_pmids":len({x["pmid"] for x in review_tasks}),
        "full_text_required_unique_pmids":len({x["pmid"] for x in pair_rows if x["route"]=="full_text_evidence_required"}),
        "selected_source_review_pmids":sum(r["source_review_level"]=="selected_sections" for r in all_rows),
        "full_text_appraisal_record_pmids":sum(r["full_text_review_record_present"] for r in all_rows),
        "declared_use_appraised_scope_rows":counts["declared_use_appraised"],
        "stale_appraisal_scope_rows":sum(x["appraisal_status"]=="stale_reassessment_required" for x in pair_rows),
        "appraisal_registry_rows_not_in_snapshot":len(set(appraisals)-used),
        "knowledge_domain_status_counts":dict(C.Counter(d["status"] for r in knowledge for d in r["domain_assessments"].values())),
        "fixed_paper_quota":None,"new_pubmed_requests":0,"validated_shared_mechanisms":0,"validated_novelty":0,"research_ready":0}
    if sum(counts.values())!=len(pair_rows) or sum(report["primary_action_counts"].values())!=len(all_rows):raise ValueError("routing loss")
    return report,all_rows,pair_rows,review_tasks,knowledge,cp

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("digest","deep","appraisals","output"):p.add_argument("--"+name,required=True,type=Path)
    p.add_argument("--feasibility",type=Path)
    a=p.parse_args()
    report,papers,scopes,tasks,knowledge,candidates=build(a.digest,a.deep,read(a.appraisals),a.feasibility)
    a.output.mkdir(parents=True,exist_ok=True)
    write(a.output/"summary.json",report)
    jsonl(a.output/"paper_assessments.jsonl",papers)
    jsonl(a.output/"scope_assessments.jsonl",scopes)
    jsonl(a.output/"qualitative_review_queue.jsonl",tasks)
    write(a.output/"category_knowledge_assessments.json",knowledge)
    write(a.output/"candidate_evidence_assessments.json",candidates)
    print("ICD_QUALITATIVE_ASSESSMENT",json.dumps(report,sort_keys=True),flush=True)
if __name__=="__main__":main()
