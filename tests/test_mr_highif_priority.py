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
if __name__=="__main__":unittest.main()
