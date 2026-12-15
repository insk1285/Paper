import unittest
import deep5, deep5_validate as v


class ValidateTests(unittest.TestCase):
    def test_every_method_has_a_pubmed_query(self):
        self.assertTrue(set(deep5.METHODS) <= set(v.PUBMED_METHOD))

    def test_judge(self):
        # 244 SGLT2 cost papers in 400 is no hole; 2 in 400 vs 10% elsewhere is
        self.assertFalse(v.judge(400, 244, [(1000, 100)])[1])
        self.assertTrue(v.judge(400, 2, [(1000, 100), (500, 50)])[1])

    def test_row_query(self):
        self.assertEqual(v.row_query("OA", "surgery", "subheading"), '("Osteoarthritis/surgery"[mh])')
        self.assertEqual(v.row_query("OA", "Chondrocytes", "context"), '"Chondrocytes"[mh]')


class ShortlistTests(unittest.TestCase):
    def test_shortlist(self):
        import json, tempfile
        from pathlib import Path
        import deep5_shortlist as sl
        with tempfile.TemporaryDirectory() as d:
            deep5.OUT = Path(d); (deep5.OUT / "CKD").mkdir()
            hole = {"disease": "CKD", "kind": "subheading", "row": "mortality", "method": "mendelian_randomization", "kept": True,
                    "pubmed": {"CKD": {"row": 4000, "row_and_method": 2}}, "pubmed_ratio_vs_others": 0.08}
            (deep5.OUT / "validated_holes.json").write_text(json.dumps({"holes": [hole]}))
            (deep5.OUT / "CKD" / "pmc_summary.json").write_text(json.dumps({"author_demand": [
                {"facet": "q:mortality", "method": "mendelian_randomization", "papers": 5, "examples": []},
                {"facet": "q:therapy", "method": "rct", "papers": 40, "examples": []}]}))
            res = sl.shortlist(3)
            self.assertEqual(len(res["confirmed_and_demanded"]), 1)
            self.assertEqual(res["demanded_not_hole"][0]["method"], "rct")


if __name__ == "__main__":
    unittest.main()
