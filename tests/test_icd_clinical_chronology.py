import unittest
from icd_clinical_chronology import chronology,interval,pmid,scientific
from icd_clinical_evidence_adjudication import stop_review
class ChronologyTest(unittest.TestCase):
    def test_temporal_scope(self):
        self.assertEqual(chronology({"pubdate":"2020 Feb","epubdate":"2019 Nov 9"},"2020-01-06"),"recorded_publication_pre_start")
        self.assertEqual(chronology({"pubdate":"2020 Feb"},"2020-02-15"),"overlaps_trial_start_or_same_day")
        self.assertEqual(chronology({"pubdate":"2021"},"2020-12-31"),"recorded_publication_after_start")
        self.assertEqual(chronology({"pubdate":"2020 Spring"},"2020-12-31"),"date_or_start_unresolved")
        self.assertEqual(chronology({"pubdate":"2020 Jan 1"},"2020-01-01"),"overlaps_trial_start_or_same_day")
        self.assertIsNone(interval("2020 Feb 31"))
    def test_numeric_ref(self):
        self.assertEqual(pmid("12345678"),"12345678")
        self.assertIsNone(pmid("10.1234/example"))
    def test_financial_futility(self):
        self.assertFalse(scientific("The trial was terminated due to financial futility."))
        self.assertTrue(scientific("The study was stopped for financial futility and lack of efficacy."))
        self.assertTrue(scientific("The trial stopped due to futility."))
        self.assertFalse(scientific("No safety concerns; business decision."))
        self.assertEqual(stop_review("financial futility")["route"],"explicit_other_stop_cue_review")
if __name__=="__main__": unittest.main()
