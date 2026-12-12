import unittest
from icd_evidence_readout import diagnose,review
class Readout(unittest.TestCase):
    def test_diagnostics(self):
        for message,expected in [("HTTP Error 429: Too Many Requests","http_429"),("incomplete or duplicate efetch","efetch_record_identity_or_completeness"),("timed out","timeout"),("unexpected XML","unexpected_xml")]:
            d=diagnose({"stop":"source_stop","source_error":message})
            self.assertEqual(d["category"],expected);self.assertFalse(d["automatic_retry_allowed"])
        self.assertFalse(diagnose({"stop":"in_flight"})["automatic_retry_allowed"])
    def test_review_preserves_query_link_not_claim(self):
        index={"1":{"links":[{"code":"A00"},{"code":"A00"}]}}
        records={"1":{"pmid":"1","source":"https://pubmed.ncbi.nlm.nih.gov/1/","title":"Study",
                 "abstract_available":True,"method_term_cues":["mr"],"abstract_mechanism_cues":["inflammation"],
                 "limitation_term_cues":["validation_needed"]}}
        manifest={"rows":[{"code":"A00","label":"Cholera","chapter":"I","non_disease_or_special":False}]}
        rows,priority=review(index,records,manifest)
        self.assertEqual(rows[0]["sampled_pmids"],1);self.assertEqual(rows[0]["limitation_candidate_pmids"],["1"])
        self.assertFalse(rows[0]["validated_disease_evidence"]);self.assertFalse(priority[0]["validated_novelty"])
