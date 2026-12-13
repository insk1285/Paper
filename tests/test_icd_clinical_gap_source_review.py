import unittest
from icd_clinical_gap_source_review import source_route, fulltext_route, APPRAISALS
from icd_clinical_pipeline import load

class GapReviewTests(unittest.TestCase):
    def test_nct_and_timing(self):
        n="NCT12345678"
        p={"title":"Results of NCT12345678","registered_nct_ids":[]}
        self.assertEqual(source_route(n,p,"recorded_publication_pre_start",{"RESULT"}),"pre_start_context_scope_review")
        self.assertEqual(source_route(n,p,"recorded_publication_after_start",{"DERIVED"}),"post_start_exact_nct_source_review")
        self.assertEqual(source_route(n,{"title":"Other trial NCT87654321"},"recorded_publication_after_start",{"RESULT"}),"post_start_registry_result_reference_scope_review")
        self.assertEqual(source_route(n,p,"date_or_start_unresolved",{"RESULT"}),"publication_or_trial_start_date_review")
        self.assertEqual(source_route(n,{},"recorded_publication_after_start",{"RESULT"}),"metadata_missing")
        self.assertEqual(source_route(n,{"title":"Other trial"},"recorded_publication_after_start",{"DERIVED"}),"post_start_indirect_context_review")
    def test_fulltext_access_not_assumed(self):
        self.assertEqual(fulltext_route({"articleids":[{"idtype":"pmc","value":"PMC123"}]}),"pmc_candidate_access_and_license_check")
        self.assertEqual(fulltext_route({"abstract_sections":[{"text":"abstract"}]}),"abstract_only_fulltext_discovery")
        self.assertEqual(fulltext_route({}),"fulltext_or_abstract_required")
    def test_curated_gates(self):
        rows=load(APPRAISALS)["appraisals"]
        self.assertEqual(len(rows),len({r["nct_id"] for r in rows}))
        for r in rows:
            self.assertFalse(r["research_ready"])
            self.assertFalse(r["novelty_validated"])
            self.assertTrue(r["overlap"] and r["datasets"] and r["sources"])
            self.assertTrue(r["falsifier"] and r["next_action"])
            for d in r["datasets"]:
                self.assertTrue(d["missing"] and d["access"])
if __name__=="__main__":unittest.main()
