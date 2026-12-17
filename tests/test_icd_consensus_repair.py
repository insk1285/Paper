import unittest
from icd_consensus_repair import americanize, same_concept, tiab_terms, consolidate

class RepairTests(unittest.TestCase):
    def test_spelling(self):
        self.assertEqual(americanize("Tularaemia"), "Tularemia")
        self.assertEqual(americanize("oesophageal haemorrhage"), "esophageal hemorrhage")

    def test_same_concept_guard(self):
        self.assertTrue(same_concept("tularemia", "Tularaemia", [], "Tularaemia"))
        self.assertFalse(same_concept("syphilis", "Early syphilis", [], "Early syphilis"))
        self.assertTrue(same_concept("rectal neoplasms", "Malignant neoplasm of rectum", [], "Malignant neoplasm of rectum"))

    def test_neoplasm_terms(self):
        t = tiab_terms({"clean_phrase": "Malignant neoplasm of colon", "label": "Malignant neoplasm of colon", "synonyms": []}, "colonic neoplasms")
        self.assertIn("colon cancer", t); self.assertIn("colonic carcinoma", t); self.assertIn("colonic neoplasms", t)

    def test_consolidate_requires_tiab_and_same_concept_mesh(self):
        planned = {"plan_sha256": "x", "rows": [
            {"code": "A", "chapter": "I", "label": "A", "previous_status": "discordant_methods", "atm_heading": "a", "atm_same_concept": True, "previous_counts": {"atm": 500}},
            {"code": "B", "chapter": "I", "label": "B", "previous_status": "discordant_methods", "atm_heading": "b", "atm_same_concept": False, "previous_counts": {"atm": 500}}]}
        res = {"A": {"tiab_v2": {"status": "ok", "count": 400}}, "B": {"tiab_v2": {"status": "ok", "count": 400}}}
        s = {r["code"]: r["status"] for r in consolidate(planned, res)["rows"]}
        self.assertEqual(s, {"A": "robust_after_repair", "B": "parent_concept_atm"})

if __name__ == "__main__":
    unittest.main()
