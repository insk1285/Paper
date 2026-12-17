import unittest
from icd_consensus_rescreen import plan

W = ' AND ("2021/01/01"[Date - Publication] : "2025/12/31"[Date - Publication])'

class RescreenTests(unittest.TestCase):
    def test_new_rows_use_tiab_and_agreeing_mesh(self):
        repair = {"rows": [{"code": "C20", "label": "Malignant neoplasm of rectum", "chapter": "II", "status": "robust_after_repair", "agreeing_mesh_methods": ["atm"]},
                           {"code": "A51", "label": "Early syphilis", "chapter": "I", "status": "parent_concept_atm", "agreeing_mesh_methods": []}]}
        rplan = {"rows": [{"code": "C20", "queries": {"tiab_v2": '("rectal cancer"[tiab])' + W}}]}
        mplan = {"rows": [{"code": "C20", "queries": {"atm": "(rectum)" + W}}]}
        gplan = {"plan_sha256": "g", "rows": [{"code": "A00", "label": "Cholera", "chapter": "I", "queries": {}}]}
        new, combined = plan(repair, rplan, mplan, gplan)
        self.assertEqual([r["code"] for r in new["rows"]], ["C20"])
        self.assertEqual(new["rows"][0]["disease_query"], '("rectal cancer"[tiab]) OR (rectum)')
        self.assertEqual(len(new["rows"][0]["queries"]), 13)
        self.assertEqual([r["code"] for r in combined["rows"]], ["A00", "C20"])

if __name__ == "__main__":
    unittest.main()
