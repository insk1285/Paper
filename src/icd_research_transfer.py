"""Build target-to-donor research dossiers from the actual matched-query evidence.

A donor is a methodological literature lead, not a validated transferable model.
No requests, source mutations, scientific novelty or dataset validation.
"""
import collections as C

ANCHORED={"source_reviewed_study_scope","literal_title_anchor_review",
          "exact_mesh_anchor_review","reference_scheme_disease_title_review"}

# Design templates are hypotheses to evaluate, not claims about a disease.
TEMPLATES={
    "gwas":("Genetic association and replication","Harmonized phenotype; ancestry-specific association and independent replication"),
    "mr":("Genetically proxied exposure and disease outcome","Instrument strength, overlap, pleiotropy, sensitivity and colocalization"),
    "transcriptomics":("Disease-relevant expression signature","Sample-level differential expression; covariate and tissue checks; independent replication"),
    "proteomics":("Protein-level disease signature","Assay QC, batch and covariate adjustment; independent targeted or cohort validation"),
    "metabolomics":("Metabolite and pathway differences","Annotation confidence, batch, diet/medication and multiple testing; validation"),
    "single_cell":("Cell-type-specific disease state","Donor-level pseudobulk; annotation and cell composition; independent donor validation"),
    "spatial":("Spatially localized disease-associated programs","Patient/section hierarchy, segmentation, spatial statistics and external tissue validation"),
    "multiomics":("Cross-layer molecular associations","Matched sample identity or justified integration; confounding, multiplicity and replication"),
    "gwas_eas":("East Asian genetic association","Ancestry and phenotype harmonization; independent East Asian replication"),
    "pqtl_mr":("Genetically proxied circulating protein and outcome","Cis-pQTL instrument QC, outcome GWAS, colocalization and sensitivity"),
    "mr_coloc":("MR with shared-variant assessment","Regional summary data, LD ancestry, distinct signals, colocalization and sensitivity"),
    "eqtl_tissue":("Tissue-specific regulatory association","Tissue context, eQTL and disease GWAS alignment; regional colocalization"),
    "gwas_single_cell":("Cell-type localization of genetic associations","GWAS and relevant cell atlas; enrichment controls and replication"),
    "single_cell_spatial":("Cell-state localization in tissue","Matched anatomy, donor-level integration, spatial validation"),
    "olink_biomarker":("Protein biomarker validation","Platform QC, clinical covariates, independent cohort and discrimination/calibration"),
    "proteomics_metabolomics":("Protein-metabolite associations","Matched samples or justified cross-cohort integration; multiplicity and external validation"),
    "gwas_eur_eas":("Cross-ancestry association comparison","Allele, LD, ancestry, phenotype and sample-overlap checks; heterogeneity"),
    "omics_independent_validation":("Independent molecular signature validation","Locked signature, independent participants and endpoint harmonization"),
    "biomarker_prognosis":("Baseline biomarker and subsequent outcome","Time origin, censoring, covariates, calibration and independent validation"),
    "drug_target_mr":("Genetic proxy of a candidate target","Target-specific instruments, colocalization, pleiotropy and safety-context review"),
}

def order(ids):
    return sorted(ids,key=int)

def build(technology,questions,intelligence,index,records,scope_detail,datasets,source_run):
    pairs={(r["pmid"],r["code"]):r["status"] for r in scope_detail["paper_scope_links"]}
    by_exact=C.defaultdict(set);by_code=C.defaultdict(set)
    for pmid,p in index.items():
        for link in p.get("links",[]):
            code=link["code"];by_code[code].add(pmid)
            if link.get("query_sha256"):by_exact[(code,link["query_sha256"])].add(pmid)
    registry=C.defaultdict(list)
    for d in datasets:registry[(d["code"],d["technology"])].append(d)
    gates={(r["code"],r["family"],r["research_type"]):r for r in intelligence["candidates"]}
    dossiers=[]
    def scope_of(pmid,code):
        return pairs.get((pmid,code),"scope_not_reviewed")
    def reference(pmid,code,relation):
        p=records.get(pmid,{})
        status=scope_of(pmid,code);s=p.get("research_structure") or {}
        return {"pmid":pmid,"source":p.get("source","https://pubmed.ncbi.nlm.nih.gov/"+pmid+"/"),
                "title":p.get("title"),"relation":relation,"scope_status":status,
                "scope_anchored":status in ANCHORED,"abstract_available":bool(p.get("abstract_available")),
                "method_cues":p.get("method_term_cues",[]),"design_cues":s.get("design_cues",[]),
                "outcome_cues":s.get("outcome_cues",[]),"statistical_method_cues":s.get("statistical_method_cues",[]),
                "sample_size_mentions":s.get("sample_size_mentions",[]),
                "limitation_cues":p.get("limitation_term_cues",[]),"validated_study_claim":False}
    def exact(row):
        q=(row.get("metric_source") or {}).get("query_sha256")
        return q,set(by_exact.get((row["code"],q),set())) if q else set()
    def refs_for(row,relation):
        q,ids=exact(row)
        # Historical sample versus a present zero is an explicit conflict, not current evidence.
        if row.get("observed")==0:
            return q,[],order(ids)
        return q,[reference(p,row["code"],relation) for p in order(ids)],[]
    def dataset_refs(code,name):
        return [{"id":d["id"],"source":d["source"],"study_group":d["study_group"],
                 "fit":d["fit"],"access":d["access"],"design":d.get("design"),
                 "limitations":d.get("limitations"),"files_verified":False,"independence_verified":False}
                for d in registry[(code,name)]]
    for family,name_key,report in (("technology","technology",technology),("question","question",questions)):
        def key(r):
            return (r.get("comparison_scope","mapped_provisional"),r["code"],r[name_key])
        rows={key(r):r for r in report["comparisons"]}
        if len(rows)!=len(report["comparisons"]):raise ValueError("duplicate comparison identity")
        for candidate in report["candidate_gaps"]:
            scope,code,name=key(candidate)
            target=rows[(scope,code,name)]
            if target["status"]!="candidate_gap":raise ValueError("candidate/comparison status mismatch")
            gate=gates[(code,family,name)]
            q,target_refs,conflicts=refs_for(target,"target_exact_query_sample")
            direct_ids={r["pmid"] for r in target_refs}
            context_ids=sorted((by_code[code]-direct_ids-set(conflicts)) & set(records),
                key=lambda p:(scope_of(p,code) not in ANCHORED,not records[p].get("abstract_available"),int(p)))
            context=[reference(p,code,"target_context_not_exact_query") for p in context_ids[:10]]
            global_peers=set(target["peers"]);chapter_peers=set(target["same_chapter"]["peers"])
            donors=[]
            for peer in sorted(global_peers|chapter_peers):
                # A different query pool cannot supply a denominator or a donor.
                pr=rows.get((scope,peer,name))
                if pr is None:raise ValueError("peer missing from same comparison pool")
                den=pr.get("recent_total");n=pr.get("observed")
                if type(n) is not int or type(den) is not int or not 0<=n<=den or den==0:
                    raise ValueError("invalid matched peer counts")
                pq,prefs,pc=refs_for(pr,"peer_exact_query_sample")
                # Same PMID on target and donor is not evidence of independent studies.
                for r in prefs:r["also_linked_to_target"]=r["pmid"] in by_code[code]
                anchored=[r for r in prefs if r["scope_anchored"] and r["abstract_available"] and not r["also_linked_to_target"]]
                shared=[]
                for g in scope_detail.get("cross_chapter_cue_hypotheses",[]):
                    ps=g["per_code_pmids"]
                    if code in ps and peer in ps and set(ps[code])-set(ps[peer]) and set(ps[peer])-set(ps[code]):
                        shared.append({"mechanism_cue":g["mechanism"],"target_pmids":ps[code],"peer_pmids":ps[peer],
                                       "validated_shared_mechanism":False})
                donors.append({"code":peer,"global_peer":peer in global_peers,"same_chapter_peer":peer in chapter_peers,
                               "observed":n,"recent_total":den,"rate_per_1000":round(n/den*1000,6),
                               "conditional_rate_per_1000":pr.get("rate_per_1000_first_component"),
                               "above_target_rate":n*target["recent_total"]>target["observed"]*den,
                               "exact_query_sha256":pq,"exact_query_references":prefs,"zero_sample_conflict_pmids":pc,
                               "scope_anchored_distinct_abstracts":len(anchored),"shared_mechanism_cue_review":shared,
                               "method_dataset_references":dataset_refs(peer,name),
                               "transferability_verified":False,"independent_cohort_verified":False})
            donors.sort(key=lambda d:(not d["above_target_rate"],not bool(d["scope_anchored_distinct_abstracts"]),
                                      not d["same_chapter_peer"],-d["rate_per_1000"],d["code"]))
            title,design=TEMPLATES[name]
            target_anchored=sum(r["scope_anchored"] and r["abstract_available"] for r in target_refs)
            donor_leads=[d for d in donors if d["above_target_rate"] and d["scope_anchored_distinct_abstracts"]]
            ds=dataset_refs(code,name)
            missing=list(gate["remaining_gates"])
            if not donor_leads:missing.append("scope_anchored_donor_method_review")
            if not target_anchored:missing.append("target_scope_and_paper_review")
            if conflicts:missing.append("zero_hit_prior_sample_conflict")
            if not any(d["fit"]=="direct_candidate" for d in ds):missing.append("direct_target_dataset_discovery")
            dossiers.append({"code":code,"label":gate["label"],"family":family,"research_type":name,"comparison_scope":scope,
                "observed":target["observed"],"expected":target["expected"],"ratio":target["ratio"],
                "conditional_expected":target.get("conditional_expected"),"conditional_ratio":target.get("conditional_ratio"),
                "same_chapter_status":target["same_chapter"]["status"],"leave_one_out_supported":target["leave_one_out_all_supported"],
                "target_exact_query_sha256":q,"target_exact_query_references":target_refs,"target_zero_sample_conflict_pmids":conflicts,
                "target_scope_anchored_abstracts":target_anchored,"target_context_references":context,
                "target_context_total_enriched":len(context_ids),"peer_donors":donors,"donor_method_review_leads":len(donor_leads),
                "proposed_research_question_template":title+" in "+gate["label"],
                "proposed_analysis_checklist":design,"required_dataset_roles":gate["required_dataset_roles"],
                "target_dataset_references":ds,"remaining_gates":sorted(set(missing)),
                "review_status":"exploratory_transfer_dossier_only","validated_novelty":False,"research_ready":False})
    if len(dossiers)!=len(gates):raise ValueError("candidate dossier coverage mismatch")
    dossiers.sort(key=lambda d:(d["same_chapter_status"]!="candidate_gap",not d["leave_one_out_supported"],
                                not bool(d["donor_method_review_leads"]),not bool(d["target_scope_anchored_abstracts"]),
                                d["ratio"],d["code"],d["research_type"]))
    return {"summary":{"source_run":source_run,"new_pubmed_requests":0,"candidate_dossiers":len(dossiers),
        "peer_links":sum(len(d["peer_donors"]) for d in dossiers),
        "candidates_with_anchored_donor_leads":sum(bool(d["donor_method_review_leads"]) for d in dossiers),
        "candidates_with_target_anchored_abstracts":sum(bool(d["target_scope_anchored_abstracts"]) for d in dossiers),
        "candidates_with_target_dataset_records":sum(bool(d["target_dataset_references"]) for d in dossiers),
        "same_chapter_supported":sum(d["same_chapter_status"]=="candidate_gap" for d in dossiers),
        "zero_sample_conflict_candidates":sum(bool(d["target_zero_sample_conflict_pmids"]) for d in dossiers),
        "validated_transferability":0,"research_ready":0,"validated_novelty":0},"dossiers":dossiers}
