import unittest
from icd_full_scope_reuse import count_evidence
from icd_dataset_feasibility import join
class ScopeEvidence(unittest.TestCase):
    def test_current_and_archive_reuse(self):
        r={"archive_matches":[{"clean":True,"count":12}],"known_checkpoint_query":False}
        self.assertEqual(count_evidence(r,None),(12,"archive_exact_clean"))
        self.assertEqual(count_evidence(r,{"status":"ok","count":12}),(12,"current_exact_clean"))
        self.assertEqual(count_evidence(r,{"status":"ok","count":13}),(None,"archive_live_count_difference"))
        self.assertEqual(count_evidence(r,{"status":"query_warning","count":0}),(None,"current_warning_or_error"))
        self.assertEqual(count_evidence(r|{"archive_matches":[{"clean":False,"count":0}]},None),(None,"archive_warning_or_error"))
        self.assertEqual(count_evidence(r|{"archive_matches":[]},None),(None,"new_exact_query"))
    def test_cohort_group_dedup(self):
        base={"code":"I46","technology":"transcriptomics","study_group":"same","fit":"direct_candidate",
              "access":"public_series_matrix_listed","file_verified":False,"independence_verified":False,"validated_novelty":False}
        c={"code":"I46","technology":"transcriptomics","dataset_roles":[{"role":"discovery","status":"unverified"}]}
        report=join([c],[base|{"id":"GSE1"},base|{"id":"GSE2"}])
        self.assertEqual(report["summary"]["questions_with_multiple_candidate_study_groups"],0)
        self.assertEqual(report["summary"]["verified_dataset_roles"],0)
        self.assertEqual(report["candidate_review"][0]["direct_study_groups"],["same"])
