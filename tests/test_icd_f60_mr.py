import math, unittest
from icd_f60_mr import harmonise, mr


class F60MRTests(unittest.TestCase):
    def test_harmonise(self):
        e = {"ea": "A", "oa": "G", "eaf": 0.3}
        self.assertEqual(harmonise(e, {"ea": "A", "oa": "G", "b": 0.1}), 0.1)
        self.assertEqual(harmonise(e, {"ea": "G", "oa": "A", "b": 0.1}), -0.1)
        self.assertEqual(harmonise(e, {"ea": "T", "oa": "C", "b": 0.1}), 0.1)
        self.assertIsNone(harmonise({"ea": "A", "oa": "T", "eaf": 0.5}, {"ea": "A", "oa": "T", "b": 0.1}))

    def test_wald(self):
        lead = {"P1": {"gene": "G1", "rsid": "rs1", "ea": "A", "oa": "G", "eaf": 0.3, "beta": 0.5, "se": 0.01, "z": 50}}
        out = {"rs1": {"ea": "G", "oa": "A", "b": -0.05, "se": 0.01, "p": 1e-6, "eaf": 0.7}}
        r = mr(lead, out)[0]
        self.assertAlmostEqual(r["wald"], 0.1); self.assertAlmostEqual(r["wald_se"], 0.02)
        self.assertTrue(r["steiger_ok"]); self.assertEqual(r["p_bonf"], r["p"])


if __name__ == "__main__":
    unittest.main()
