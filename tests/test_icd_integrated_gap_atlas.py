import unittest
from icd_integrated_gap_atlas import routes,case_check,keyed
class IntegratedAtlasTests(unittest.TestCase):
    def test_discovery_not_data_veto(self):
        r=routes(False,{}, {})
        self.assertIn("novel_question_discovery_independent_of_data_access",r)
        self.assertIn("unresolved_trial_mapping_not_evidence_of_absence",r)
        self.assertIn("retrieve_missing_academic_evidence",r)
    def test_clinical_routes(self):
        r=routes(False,{"pathogenesis":{"source_review_candidate_pmids":["1"]}},{"active":2,"completed":1,"stopped":3,"unknown":1})
        for name in ["ongoing_development_rationale","completed_trial_outcome_and_regulatory_review","negative_or_stopped_program_rationale_review","uncertain_registry_status_review","appraise_academic_sources_and_counterevidence"]:
            self.assertIn(name,r)
        self.assertNotIn("unresolved_trial_mapping_not_evidence_of_absence",r)
        self.assertNotIn("clinical_success",r)
    def test_special_scope(self):
        self.assertEqual(routes(True,{},{"active":2}),["special_scope_clinical_or_epidemiological_review"])
    def test_case_dates_and_status(self):
        r={"nct_id":"NCT12345678","start":"2020-01-01","registry_status":"ACTIVE_NOT_RECRUITING","sponsor":"X","novelty_validated":False,"research_ready":False,"residual_question":"Q","new_experiment_option":"E","falsifier":"F","sources":[{"role":"pre_start_primary","date":"2019-12-31","url":"https://example.org","finding":"source"}]}
        x={"trial_start":"2020-01-01","status":"ACTIVE_NOT_RECRUITING","lead_sponsor":{"name":"X"}}
        case_check(r,x)
        with self.assertRaises(ValueError):case_check(r,{**x,"status":"COMPLETED"})
        with self.assertRaises(ValueError):case_check({**r,"sources":[{**r["sources"][0],"date":"2020-01-01"}]},x)
        with self.assertRaises(ValueError):keyed([{"code":"A"},{"code":"A"}],"code")
if __name__=="__main__":unittest.main()
