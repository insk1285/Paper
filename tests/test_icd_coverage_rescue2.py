import tempfile, unittest
from pathlib import Path
from icd_coverage_rescue2 import classify, drop_missing, gap_plan, parse_v2, plan


class Rescue2Tests(unittest.TestCase):
    def test_drop_missing_exact_parts(self):
        terms = ["Tetanus+Infant, Newborn", "Tetanus", "tetanus neonatorum"]
        self.assertEqual(drop_missing(terms, ['"Infant, Newborn"[mh]']), ["Tetanus", "tetanus neonatorum"])
        self.assertEqual(drop_missing(terms, ['"tetanus neonatorum"[tiab]']), terms[:2])
        self.assertEqual(drop_missing(terms, []), terms)

    def test_plan_classify_gap(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "curated_v2_x.txt"
            p.write_text("# c\nA33|Tetanus+Infant, Newborn;Tetanus Neonatorum|neonatal tetanus;tetanus neonatorum\nC97|SKIP:residual\nC16|Stomach Neoplasms|cardia cancer\n")
            cur = parse_v2([p])
        rm = {"rows": [
            {"code": "A33", "label": "Tetanus neonatorum", "chapter": "I", "status": "still_discordant"},
            {"code": "C97", "label": "Multiple", "chapter": "II", "status": "still_discordant"},
            {"code": "C16", "label": "Stomach", "chapter": "II", "status": "no_mesh_literature"},
            {"code": "A00", "label": "Cholera", "chapter": "I", "status": "robust_rescued"}]}
        pl = plan(rm, cur)
        self.assertEqual([r["code"] for r in pl["rows"]], ["A33", "C97", "C16"])
        self.assertEqual(pl["query_count"], 8)
        warn = {"status": "query_warning", "count": 200, "warnings": {"phrasesnotfound": ["Tetanus Neonatorum[mh]"], "phrasesignored": []}}
        raw = {("A33", "mesh_mh"): {"status": "ok", "count": 5000}, ("A33", "mesh_noexp"): warn,
               ("A33", "mesh_majr"): {"status": "ok", "count": 90}, ("A33", "tiab"): {"status": "ok", "count": 300},
               ("C16", "mesh_mh"): {"status": "ok", "count": 90000}, ("C16", "mesh_noexp"): {"status": "ok", "count": 80000},
               ("C16", "mesh_majr"): {"status": "ok", "count": 50000}, ("C16", "tiab"): {"status": "ok", "count": 1000}}
        m = classify(pl, raw)
        st = {r["code"]: r for r in m["rows"]}
        self.assertEqual((st["A33"]["status"], st["A33"]["method"]), ("robust_v2", "mesh_noexp"))
        self.assertEqual(st["A33"]["mesh_used"], ["Tetanus+Infant, Newborn"])
        self.assertEqual(st["C97"]["status"], "skipped_v2")
        self.assertEqual(st["C16"]["status"], "still_discordant_v2")
        g = gap_plan(m)
        self.assertEqual(g["codes"], 1)
        self.assertEqual(g["rows"][0]["source"], "rescue2")
        self.assertEqual(g["rows"][0]["disease_query"],
                         '((Tetanus[mh:noexp] AND Infant, Newborn[mh:noexp])) OR ("neonatal tetanus"[tiab] OR "tetanus neonatorum"[tiab])')
        self.assertEqual(len(g["rows"][0]["queries"]), 13)


if __name__ == "__main__":
    unittest.main()
