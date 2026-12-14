import tempfile, unittest
from pathlib import Path
from icd_coverage_rescue import classify, gap_plan, mesh_variant, parse_overrides, rescue_plan


class RescueTests(unittest.TestCase):
    def test_variant_syntax(self):
        self.assertEqual(mesh_variant(["Tetanus", "Birth Injuries+Intracranial Hemorrhages"], "majr"),
                         "Tetanus[majr] OR (Birth Injuries[majr] AND Intracranial Hemorrhages[majr])")

    def test_plan_classify_and_gap(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "o.txt"; p.write_text("# x\nD38|SKIP:no concept\nP10|Birth Injuries+Intracranial Hemorrhages|neonatal subdural hemorrhage\n")
            ov = parse_overrides(p)
        fm = {"rows": [
            {"code": "A34", "label": "Obstetrical tetanus", "chapter": "I", "status": "discordant_methods", "tiab_used": ["obstetric tetanus"]},
            {"code": "D38", "label": "x", "chapter": "II", "status": "single_method", "tiab_used": []},
            {"code": "P10", "label": "y", "chapter": "XVI", "status": "single_method", "tiab_used": []},
            {"code": "A00", "label": "z", "chapter": "I", "status": "robust_curated", "tiab_used": ["cholera"]}]}
        fp = {"rows": [{"code": "A34", "mesh": ["Tetanus"], "tiab": ["obstetric tetanus"]},
                       {"code": "D38", "mesh": ["Neoplasms"], "tiab": ["x"]}, {"code": "P10", "mesh": ["Hemorrhage"], "tiab": ["x"]}]}
        plan = rescue_plan(fm, fp, ov)
        self.assertEqual([r["code"] for r in plan["rows"]], ["A34", "D38", "P10"])
        self.assertEqual(plan["query_count"], 8)
        raw = {("A34", "mesh_mh"): {"status": "ok", "count": 10000}, ("A34", "mesh_noexp"): {"status": "ok", "count": 9000},
               ("A34", "mesh_majr"): {"status": "ok", "count": 300}, ("A34", "tiab"): {"status": "ok", "count": 140},
               ("P10", "mesh_mh"): {"status": "ok", "count": 50}, ("P10", "mesh_noexp"): {"status": "ok", "count": 0},
               ("P10", "mesh_majr"): {"status": "ok", "count": 0}, ("P10", "tiab"): {"status": "ok", "count": 400}}
        m = classify(plan, raw)
        st = {r["code"]: (r["status"], r.get("method")) for r in m["rows"]}
        self.assertEqual(st["A34"], ("robust_rescued", "mesh_majr"))
        self.assertEqual(st["D38"], ("skipped_rescue", None))
        self.assertEqual(st["P10"], ("still_discordant", "mesh_mh"))
        g = gap_plan(m)
        self.assertEqual(g["rows"][0]["disease_query"], '(Tetanus[majr]) OR ("obstetric tetanus"[tiab])')
        self.assertEqual(len(g["rows"][0]["queries"]), 13)


if __name__ == "__main__":
    unittest.main()
