import tempfile, unittest
from pathlib import Path
from icd_coverage_fill import parse_curated, uncovered, map_plan, classify, gap_plan, keep_terms, usable


class CoverageFillTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(); d = Path(self.tmp.name)
        (d / "curated_x.txt").write_text("# header\nA01|Typhoid Fever|typhoid fever;enteric fever\nO80|SKIP:administrative\nB01|Varicella|chickenpox\n")
        self.cur = parse_curated(d.glob("curated_*.txt"))
        cons = {"rows": [{"code": c, "label": c, "chapter": "I", "status": s} for c, s in
                         [("A00", "robust_multi_method"), ("A01", "single_method"), ("O80", "unmapped"), ("B01", "unmapped"), ("C20", "unmapped")]]}
        rep = {"rows": [{"code": "C20", "status": "robust_after_repair"}]}
        self.rows = uncovered(cons, rep)

    def tearDown(self): self.tmp.cleanup()

    def test_uncovered_excludes_robust_and_repaired(self):
        self.assertEqual([r["code"] for r in self.rows], ["A01", "O80", "B01"])

    def test_plan_and_skip(self):
        p = map_plan(self.rows, self.cur)
        self.assertEqual(p["query_count"], 4)
        self.assertIn('"Typhoid Fever"[MeSH Terms]', p["rows"][0]["queries"]["curated_mesh"])
        self.assertEqual(p["rows"][1]["skip"], "administrative")
        with self.assertRaises(ValueError): map_plan(self.rows + [{"code": "Z99", "label": "", "chapter": "", "status": ""}], self.cur)

    def test_classify_fold_rule_and_not_found(self):
        p = map_plan(self.rows, self.cur)
        raw = {("A01", "curated_mesh"): {"status": "ok", "count": 100},
               ("A01", "curated_tiab"): {"status": "query_warning", "count": 250, "warnings": {"quotedphrasesnotfound": ['"enteric fever"[tiab]']}},
               ("B01", "curated_mesh"): {"status": "ok", "count": 1000},
               ("B01", "curated_tiab"): {"status": "ok", "count": 100}}
        m = classify(p, raw)
        st = {r["code"]: r["status"] for r in m["rows"]}
        self.assertEqual(st, {"A01": "robust_curated", "O80": "skipped_curated", "B01": "discordant_methods"})
        a01 = m["rows"][0]
        self.assertEqual(a01["tiab_used"], ["typhoid fever"])
        g = gap_plan(m)
        self.assertEqual(g["codes"], 1)
        self.assertEqual(g["rows"][0]["disease_query"], '("Typhoid Fever"[MeSH Terms]) OR ("typhoid fever"[tiab])')
        self.assertEqual(len(g["rows"][0]["queries"]), 13)

    def test_usable_rejects_other_warnings(self):
        self.assertFalse(usable({"status": "query_warning", "count": 5, "warnings": {"phrasesignored": ["of"]}}))
        self.assertFalse(usable({"status": "source_stop", "count": None}))
        self.assertTrue(usable({"status": "query_warning", "count": 5, "warnings": {"phrasesignored": [], "quotedphrasesnotfound": ['"x"[tiab]'], "outputmessages": []}}))
        self.assertEqual(keep_terms(["A b", "c"], ['"a b"[MeSH Terms]']), ["c"])


if __name__ == "__main__":
    unittest.main()
