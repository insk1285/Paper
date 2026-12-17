import tempfile, unittest
from pathlib import Path
from icd_consensus_mapping import clean, scope_type, consolidate, plan, shard, collect, results_from, usable

EVIDENCE = Path(__file__).resolve().parents[1] / "migration" / "evidence"
def rec(n, tr="", **kw): return dict(status="ok", count=n, query_translation=tr, **kw)
MESH = '"breast neoplasms"[MeSH Terms] OR breast cancer[All Fields]'

class ConsensusMappingTests(unittest.TestCase):
    def test_label_cleaning_and_scope(self):
        self.assertEqual(clean("Acute nasopharyngitis [common cold]"), ("Acute nasopharyngitis", ["common cold"]))
        self.assertEqual(clean("Other and unspecified syphilis")[0], "syphilis")
        self.assertEqual(scope_type("Other rheumatoid arthritis"), "residual")
        self.assertEqual(scope_type("Calculus of urinary tract in diseases classified elsewhere"), "manifestation_elsewhere")
        self.assertEqual(scope_type("Migraine"), "specific")

    def test_atm_without_mesh_and_missing_phrase_are_not_counts(self):
        self.assertIsNone(usable(dict(rec(50, "breast[All Fields]"), method="atm")))
        self.assertEqual(usable(dict(rec(50, MESH), method="atm")), 50)
        self.assertIsNone(usable(dict(rec(0, warnings={"quotedphrasesnotfound": ["x"]}), method="clean_tiab")))

    def test_consolidation_statuses(self):
        planned = {"plan_sha256": "x", "rows": [
            {"code": "A", "chapter": "I", "label": "A", "scope_type": "specific"},
            {"code": "B", "chapter": "I", "label": "B", "scope_type": "specific"},
            {"code": "C", "chapter": "II", "label": "Other C", "scope_type": "residual"},
            {"code": "D", "chapter": "II", "label": "D", "scope_type": "specific"}]}
        res = {"A": {"atm": rec(100, MESH), "clean_tiab": rec(120)},
               "B": {"atm": rec(1000, MESH), "clean_tiab": rec(10)},
               "C": {"atm": rec(100, MESH), "clean_tiab": rec(100)},
               "D": {"atm": {"status": "source_stop", "count": None}}}
        s = {r["code"]: r for r in consolidate(planned, res)["rows"]}
        self.assertEqual(s["A"]["status"], "robust_multi_method"); self.assertEqual(s["A"]["consensus_count"], 110.0)
        self.assertEqual(s["B"]["status"], "discordant_methods")
        self.assertEqual(s["C"]["status"], "parent_concept_only_residual")
        self.assertEqual(s["D"]["status"], "unmapped"); self.assertIsNone(s["D"]["consensus_count"])

    def test_shards_partition_and_resume(self):
        p = plan(EVIDENCE)
        self.assertEqual(p["codes"], 1298)
        parts = [shard(p, i, 4)["rows"] for i in range(4)]
        self.assertEqual(sorted(r["code"] for part in parts for r in part), sorted(r["code"] for r in p["rows"]))
        calls = []
        def fetch(q): calls.append(q); return {"status": "ok", "count": 1}
        small = {"rows": [{"code": "A", "queries": {"atm": "q1", "clean_tiab": "q2"}}]}
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "new" / "r.jsonl"; collect(small, f, fetch); collect(small, f, fetch)
            self.assertEqual(len(calls), 2); self.assertEqual(set(results_from([f])["A"]), {"atm", "clean_tiab"})

if __name__ == "__main__":
    unittest.main()
