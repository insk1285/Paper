import unittest
from gene_evidence.triage import mention,screen,flags
class EvidenceTests(unittest.TestCase):
    def setUp(self): self.g={"taxid":9606,"gene_id":"6772","official_symbol":"STAT1"}
    def test_symbol_boundaries(self):
        self.assertTrue(mention("STAT1","STAT1-dependent"))
        self.assertFalse(mention("STAT1","STAT10"))
        self.assertFalse(mention("STAT1","stat1"))
    def test_priority(self):
        p={"title":"STAT1 activity","abstractText":"STAT1 knockdown followed by RNA-seq."}
        r=screen(self.g,p,"123")
        self.assertEqual(r["screening_status"],"priority_perturbation_transcript")
        self.assertEqual(r["claim_status"],"not_curated")
        self.assertNotIn("abstractText",r)
    def test_context_not_claim(self):
        r=screen(self.g,{"title":"STAT1","abstractText":"Increased expression of another gene and mRNA levels."},"123")
        self.assertEqual(r["screening_status"],"priority_expression_transcript")
        self.assertNotIn("expression_direction",r)
    def test_missing(self):
        self.assertEqual(screen(self.g,{},"1")["screening_status"],"metadata_missing")
        self.assertEqual(screen(self.g,{"title":"STAT1"},"1")["screening_status"],"abstract_missing")
    def test_review(self):
        p={"title":"STAT1","abstractText":"STAT1 knockdown RNA-seq.","pubTypeList":{"pubType":["Review"]}}
        self.assertEqual(screen(self.g,p,"1")["screening_status"],"review_article")
if __name__=="__main__": unittest.main()
