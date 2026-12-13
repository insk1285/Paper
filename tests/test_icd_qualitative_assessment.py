import copy,json,tempfile,unittest
from pathlib import Path
from icd_qualitative_assessment import build, review_domains

class QualitativeAssessmentTest(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name);self.deep=self.root/"deep";self.deep.mkdir()
        self.categories=[{"code":"A","label":"A","track":"disease_mechanism_clinical"},{"code":"B","label":"B","track":"disease_mechanism_clinical"},{"code":"C","label":"C","track":"symptom_phenotype"}]
        self.papers=[self.paper("1")]
        self.candidates=[];self.reviews=[];self.leads=[];self.queue=[]
        self.registry={"version":1,"appraisals":[]}
    def paper(self,p,**kw):
        return dict(pmid=p,title="Study "+p,source="https://pubmed.ncbi.nlm.nih.gov/"+p+"/",
            status="abstract_cues_digested",source_evidence_sha256="paper-"+p,
            scope_status_by_code={"A":"literal_title_anchor_review"},publication_types=[],
            method_cues=[],mechanism_cues=[],outcome_cues=[],design_cues=[],
            subtype_axis_cues=[],result_direction_cues=[],limitation_cues=[])|kw
    def write(self,p,o):
        p.write_text(json.dumps(o),encoding="utf-8")
    def run_build(self,source=1):
        self.write(self.root/"summary.json",{"source_run":source,"unique_pmids":len(self.papers),"categories_total":len(self.categories),"candidate_digests":len(self.candidates)})
        self.write(self.deep/"summary.json",{"source_run":source})
        self.write(self.root/"category_digests.json",self.categories)
        self.write(self.root/"candidate_digests.json",self.candidates)
        self.write(self.deep/"reviewed_studies.json",self.reviews)
        self.write(self.deep/"source_review_queue.json",self.queue)
        self.write(self.deep/"candidate_method_transfer_review.json",self.leads)
        (self.root/"paper_digests.jsonl").write_text("".join(json.dumps(r)+"\n" for r in self.papers),encoding="utf-8")
        return build(self.root,self.deep,self.registry)
    def candidate(self,**kw):
        return {"code":"A","research_type":"gwas","target_exact_anchored_abstract_references":[{"pmid":"1"}]}|kw
    def appraisal(self,row,level="full_text_and_relevant_supplements",status="supported_for_declared_use"):
        return {"pmid":row["pmid"],"code":row["code"],"assessment_identity_sha256":row["assessment_identity_sha256"],
            "review_level":level,"reviewer_rationale":"synthetic test rationale",
            "domain_findings":{d:{"status":status,"source_url":"https://example.org/study","locator":"Methods Table 1","rationale":"synthetic source locator test"} for d in row["required_evidence_domains"]}}
    def test_context_not_certification(self):
        s,_,rows,_,k,_=self.run_build()
        self.assertEqual(rows[0]["route"],"screening_context_only")
        self.assertFalse(rows[0]["evidence_sufficient_for_declared_use"])
        self.assertFalse(k[0]["knowledge_complete"])
        self.assertEqual(s["validated_novelty"],0)
    def test_no_fixed_quota(self):
        self.papers=[self.paper(str(i),method_cues=["proteomics"]) for i in range(1,151)]
        s,*_=self.run_build()
        self.assertEqual(s["full_text_required_unique_pmids"],150)
        self.assertIsNone(s["fixed_paper_quota"])
    def test_mechanism_requires_claim_appraisal(self):
        self.papers[0].update(mechanism_cues=["inflammation"],outcome_cues=["progression"])
        _,_,rows,*_=self.run_build()
        self.assertEqual(rows[0]["route"],"full_text_evidence_required")
        self.assertIn("mechanism_evidence",rows[0]["unresolved_evidence_domains"])
    def test_exact_reference_with_sparse_abstract(self):
        self.candidates=[self.candidate()]
        _,_,rows,*_=self.run_build()
        self.assertIn("target_overlap",rows[0]["reasons"])
        self.assertEqual(rows[0]["route"],"full_text_evidence_required")
    def test_no_metadata_not_a_negative_result(self):
        self.papers[0].update(status="metadata_pending",scope_status_by_code={"A":"scope_not_reviewed"})
        self.candidates=[self.candidate(target_exact_anchored_abstract_references=[],target_exact_unresolved_references=[{"pmid":"1"}])]
        _,_,rows,*_=self.run_build()
        self.assertEqual(rows[0]["route"],"metadata_or_structure_required")
        self.assertIn("target_overlap",rows[0]["reasons"])
    def test_unanchored_biological_cue_requires_scope(self):
        self.papers[0].update(scope_status_by_code={"A":"query_link_only_scope_unresolved"},mechanism_cues=["inflammation"])
        _,_,rows,*_=self.run_build()
        self.assertEqual(rows[0]["route"],"scope_review_required")
    def test_exclusion_is_per_disease(self):
        self.papers[0].update(scope_status_by_code={"A":"literal_title_anchor_review","B":"exact_mesh_anchor_review"},method_cues=["single_cell"])
        self.reviews=[{"pmid":"1","target_codes":["B"],"adjacent_not_equivalent_codes":["A"]}]
        s,_,rows,*_=self.run_build()
        self.assertEqual(rows[0]["route"],"excluded_from_direct_evidence")
        self.assertEqual(rows[1]["route"],"full_text_evidence_required")
        self.assertEqual(s["full_text_required_unique_pmids"],1)
    def test_retraction_hold_overrides_signals(self):
        self.papers[0].update(publication_types=["Retracted Publication"],method_cues=["gwas"])
        s,_,rows,*_=self.run_build()
        self.assertEqual(rows[0]["route"],"integrity_review_hold")
        self.assertEqual(s["full_text_required_unique_pmids"],0)
    def test_null_terms_not_declared_conflict(self):
        self.papers[0]["result_direction_cues"]=["null"]
        _,_,rows,*_=self.run_build()
        self.assertIn("negative_or_mixed_result",rows[0]["reasons"])
        self.assertEqual(rows[0]["route"],"full_text_evidence_required")
    def test_partial_review_does_not_close(self):
        self.papers[0]["method_cues"]=["gwas"]
        _,_,rows,*_=self.run_build()
        self.registry["appraisals"]=[self.appraisal(rows[0],"selected_sections")]
        s,_,rows,*_=self.run_build()
        self.assertEqual(rows[0]["route"],"full_text_evidence_required")
        self.assertEqual(s["full_text_appraisal_record_pmids"],0)
    def test_full_appraisal_needs_all_relevant_domains(self):
        self.papers[0]["method_cues"]=["gwas"]
        _,_,rows,*_=self.run_build()
        a=self.appraisal(rows[0]);self.registry["appraisals"]=[a]
        a["domain_findings"].pop("method_reproducibility")
        _,_,rows,*_=self.run_build()
        self.assertEqual(rows[0]["route"],"full_text_evidence_required")
        self.assertIn("method_reproducibility",rows[0]["unresolved_evidence_domains"])
    def test_context_change_reopens_appraisal(self):
        self.papers[0]["method_cues"]=["gwas"]
        _,_,rows,*_=self.run_build()
        self.registry["appraisals"]=[self.appraisal(rows[0])]
        s,_,rows,*_=self.run_build()
        self.assertEqual(rows[0]["route"],"declared_use_appraised")
        self.assertEqual(s["validated_novelty"],0)
        self.papers.append(self.paper("2",mechanism_cues=["immune"]))
        s,_,rows,*_=self.run_build(source=2)
        self.assertEqual(rows[0]["appraisal_status"],"stale_reassessment_required")
        self.assertEqual(s["stale_appraisal_scope_rows"],1)
        self.assertFalse(rows[0]["evidence_sufficient_for_declared_use"])
    def test_contradiction_and_access_block(self):
        self.papers[0]["method_cues"]=["gwas"]
        _,_,rows,*_=self.run_build()
        a=self.appraisal(rows[0]);self.registry["appraisals"]=[a]
        a["domain_findings"]["phenotype_scope"]["status"]="contradicted"
        _,_,rows,*_=self.run_build()
        self.assertEqual(rows[0]["route"],"conflicting_evidence_review_required")
        a["domain_findings"]["phenotype_scope"]["status"]="access_blocked"
        _,_,rows,*_=self.run_build()
        self.assertEqual(rows[0]["route"],"source_access_blocked")
    def test_empty_rationale_and_locator_fail_closed(self):
        self.papers[0]["method_cues"]=["gwas"]
        _,_,rows,*_=self.run_build()
        a=self.appraisal(rows[0]);a["domain_findings"]["phenotype_scope"]["locator"]=""
        self.registry["appraisals"]=[a]
        with self.assertRaises(ValueError):self.run_build()
    def test_missing_source_role_not_silently_skipped(self):
        self.candidates=[self.candidate(target_exact_anchored_abstract_references=[{"pmid":"999"}])]
        with self.assertRaises(ValueError):self.run_build()
    def test_all_transfer_references_retained(self):
        self.papers.append(self.paper("2",scope_status_by_code={"B":"literal_title_anchor_review"}))
        self.candidates=[self.candidate(target_exact_anchored_abstract_references=[])]
        self.leads=[{"target_code":"A","research_type":"gwas","donor_code":"B","target_context_pmids":["1"],"donor_exact_query_pmids":["2"]}]
        _,_,rows,*_=self.run_build()
        self.assertIn("context_mechanism",rows[0]["reasons"])
        self.assertIn("donor_method",rows[1]["reasons"])
    def test_all_not_applicable_does_not_confirm_scope(self):
        self.papers[0]["method_cues"]=["gwas"]
        _,_,rows,*_=self.run_build()
        self.registry["appraisals"]=[self.appraisal(rows[0],status="not_applicable")]
        _,_,rows,*_=self.run_build()
        self.assertFalse(rows[0]["evidence_sufficient_for_declared_use"])

    def test_partial_appraisal_metrics_preserve_unresolved(self):
        self.papers[0]["method_cues"]=["gwas"]
        _,_,rows,*_=self.run_build()
        a=self.appraisal(rows[0],"selected_sections")
        a["domain_findings"]["independent_validation"]["status"]="unresolved"
        self.registry["appraisals"]=[a]
        s,_,rows,*_=self.run_build()
        self.assertEqual(s["recorded_appraisal_scope_rows"],1)
        self.assertEqual(s["recorded_appraisal_unique_pmids"],1)
        self.assertEqual(s["selected_section_appraisal_scope_rows"],1)
        self.assertEqual(s["recorded_domain_finding_status_counts"]["unresolved"],1)
        self.assertEqual(s["recorded_appraisal_unresolved_domain_rows"],1)
        self.assertEqual(rows[0]["route"],"full_text_evidence_required")
        self.assertEqual(s["full_text_appraisal_record_pmids"],0)
        self.papers.append(self.paper("2",method_cues=["gwas"]))
        s,_,rows,*_=self.run_build(source=2)
        self.assertEqual(s["recorded_appraisal_scope_rows"],0)
        self.assertEqual(s["stale_appraisal_scope_rows"],1)

    def test_source_observations_survive_context_change_without_closing_domains(self):
        self.papers[0]["method_cues"]=["gwas"]
        _,_,rows,*_=self.run_build()
        a=self.appraisal(rows[0],"selected_sections")
        a["source_observation_binding"]={"source_evidence_sha256":rows[0]["source_evidence_sha256"],"scope_status":rows[0]["scope_status"],"scope_exclusion":None,"domains":["population_and_design","assay_and_specimen"]}
        self.registry["appraisals"]=[a]
        self.papers.append(self.paper("2",method_cues=["gwas"]))
        s,_,rows,*_=self.run_build(source=2)
        self.assertEqual(s["stale_scope_rows_with_reusable_source_observations"],1)
        self.assertEqual(s["source_observation_count"],2)
        self.assertEqual(rows[0]["appraisal_status"],"stale_reassessment_required")
        self.assertEqual(rows[0]["domain_findings"],{})
        self.assertIn("population_and_design",rows[0]["unresolved_evidence_domains"])
        self.assertFalse(rows[0]["evidence_sufficient_for_declared_use"])
        self.papers[0]["source_evidence_sha256"]="changed"
        s,*_=self.run_build(source=3)
        self.assertEqual(s["source_observation_count"],0)

    def test_source_observation_cannot_certify_transfer_or_novelty(self):
        from icd_qualitative_assessment import source_observations
        a={"source_observation_binding":{"source_evidence_sha256":"x","scope_status":"s","scope_exclusion":None,"domains":["transfer_applicability"]}}
        with self.assertRaises(ValueError):source_observations(a,"x","s",None)
        self.assertEqual(source_observations(a,"x","s",None,True),{})
