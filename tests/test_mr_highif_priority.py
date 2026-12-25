import unittest
from mr_highif_priority import classify
class PriorityTests(unittest.TestCase):
    def test_unknown_dedup_group(self):
        rows,report=classify([
            {"PMID":"1","journal":"Metabolism: clinical and experimental","provisional_disease_tags":"CAD;T2D;CAD"},
            {"pmid":"2","journal":"not known","tags":["CAD"]},
            {"pmid":"3"}])
        self.assertEqual(report["unique_records"],3)
        self.assertEqual(report["status_counts"],{"gt10_priority":1,"jif_unknown":2})
        self.assertEqual(report["group_counts"]["CAD"]["gt10_priority"],1)
        self.assertEqual(rows[0]["jif"],16.7)
        self.assertFalse(rows[0]["full_text_appraised"])
        self.assertIsNone(rows[1]["jif"])
        self.assertEqual(report["source_requests"],0)
    def test_duplicate_rejected(self):
        with self.assertRaises(ValueError):classify([{"pmid":"1"},{"pmid":"1"}])
    def test_checkpoint_metadata_capture(self):
        from icd_paper_corpus import decode_batch
        raw=b'<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>1</PMID><Article><Journal><ISSN>0026-0495</ISSN><Title>Metabolism: clinical and experimental</Title></Journal><ArticleTitle>Mendelian randomization</ArticleTitle></Article></MedlineCitation></PubmedArticle></PubmedArticleSet>'
        rec=decode_batch(raw,["1"])["records"][0]
        self.assertEqual(rec["journal_title"],"Metabolism: clinical and experimental")
        self.assertEqual(rec["journal_issn"],"0026-0495")
        self.assertEqual(classify([rec])[0][0]["priority"],"gt10_priority")
if __name__=="__main__":unittest.main()
