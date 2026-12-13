import unittest
from icd_clinical_evidence_adjudication import stop_review,nct_from_report,pubmed_query,report_relation
class AdjudicationTests(unittest.TestCase):
    def test_stop_review(self):
        self.assertEqual(stop_review(None)["route"],"missing_reported_reason")
        self.assertEqual(stop_review("The trial stopped due to lack of efficacy.")["route"],"explicit_scientific_stop_cue_review")
        self.assertEqual(stop_review("No safety concerns; business decision.")["route"],"negation_or_mixed_context_review")
        self.assertEqual(stop_review("Primary endpoint was met.")["route"],"explicit_other_stop_cue_review")
        self.assertEqual(stop_review("Poor recruitment and lack of funding.")["route"],"multiple_reported_reason_cues_review")
        self.assertEqual(stop_review("Primary endpoint was not met.")["route"],"ambiguous_reported_reason_review")
    def test_nct_identity(self):
        r={"origin":"CLINICAL_TRIAL","source":"ClinicalTrials.gov","url":"https://clinicaltrials.gov/study/NCT12345678"}
        self.assertEqual(nct_from_report(r),"NCT12345678")
        self.assertIsNone(nct_from_report({**r,"url":"https://example.com/NCT12345678"}))
        self.assertIsNone(nct_from_report({**r,"url":"https://clinicaltrials.gov/study/NCT12345678?id=NCT87654321"}))
    def test_prestart(self):
        self.assertIn("2024/02/29",pubmed_query("Drug A","Disease B","2024-03-01"))
        self.assertIsNone(pubmed_query("Drug A","Disease B","2024-03"))
        self.assertIsNone(pubmed_query("Drug A","Disease B","1900-01-01"))
    def test_report_pair(self):
        t={"experimental_arm_drug_name_candidates":["D1"],"new_ontology_context":[{"disease_ids":["E1"]}],"status":"RECRUITING"}
        r={"id":"id","url":"https://clinicaltrials.gov/study/NCT12345678","type":"INDICATION","drugs":[{"drugId":"D1"}],"diseases":[{"diseaseId":"E1"}],"qualityControls":None,"trialOverallStatus":"RECRUITING","trialStopReasonCategories":None,"trialLiterature":None,"clinicalStage":"PHASE1","trialPrimaryPurpose":"TREATMENT"}
        self.assertTrue(report_relation(t,r)["singleton_pair_context"])
        self.assertFalse(report_relation(t,{**r,"drugs":[{"drugId":"D1"},{"drugId":None}]})["singleton_pair_context"])
        self.assertFalse(report_relation(t,{**r,"qualityControls":["UNVALIDATED_INDICATION"]})["singleton_pair_context"])
        self.assertTrue(report_relation(t,{**r,"trialOverallStatus":"Completed"})["status_differs"])
if __name__=="__main__":unittest.main()
