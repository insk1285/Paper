import json, tempfile, unittest
from pathlib import Path
from icd_mapping_sensitivity import analyze, chapter_order, collect, spearman, bottom, jaccard, plan, offline, results_from

EVIDENCE = Path(__file__).resolve().parents[1] / "migration" / "evidence"

def ok(n): return {"status": "ok", "count": n}

class MappingSensitivityTests(unittest.TestCase):
    def test_chapter_order(self):
        self.assertEqual([chapter_order(c) for c in ("I", "IV", "IX", "XIV", "XIX", "XXII")], [1, 4, 9, 14, 19, 22])

    def test_spearman_and_overlap(self):
        self.assertEqual(spearman([1, 2, 3, 4], [10, 20, 30, 40]), 1.0)
        self.assertEqual(spearman([1, 2, 3, 4], [4, 3, 2, 1]), -1.0)
        self.assertEqual(jaccard(bottom(list("abcd"), [1, 2, 3, 4], 0.5), bottom(list("abcd"), [4, 3, 2, 1], 0.5)), 0.0)

    def test_warning_or_missing_is_held_not_zero(self):
        planned = {"plan_sha256": "x", "rows": [{"code": c, "chapter": "I", "label": c} for c in "ABCD"]}
        res = {c: {"label_tiab": ok(i), "mesh": ok(10 * i), "union": ok(11 * i)} for i, c in enumerate("ABCD", 1)}
        res["D"]["mesh"] = {"status": "query_warning", "count": 0}
        out = analyze(planned, res)
        self.assertEqual(out["analyzed_codes"], 3)
        self.assertEqual(out["held_codes"], {"mesh": 1})
        self.assertEqual(out["pairs"]["label_tiab_vs_mesh"]["spearman"], 1.0)

    def test_collect_resumes_and_skips_clean(self):
        planned = {"rows": [{"code": "A", "queries": {"label_tiab": "q1", "mesh": "q2", "union": "q3"}}]}
        calls = []
        def fetch(q): calls.append(q); return {"status": "ok", "count": 1}
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "raw.jsonl"
            collect(planned, p, fetch); collect(planned, p, fetch)
            self.assertEqual(len(calls), 3)
            self.assertEqual(set(results_from(p)["A"]), {"label_tiab", "mesh", "union"})

    def test_plan_and_offline_on_committed_evidence(self):
        p = plan(EVIDENCE)
        self.assertGreater(p["codes"], 200)
        self.assertTrue(all("[MeSH Terms]" in r["queries"]["mesh"] for r in p["rows"]))
        o = offline(EVIDENCE)
        self.assertEqual(o["disease_categories"], 1298)
        self.assertEqual(sum(v for k, v in o["status_counts"].items() if ":" not in k), 1298)

if __name__ == "__main__":
    unittest.main()
