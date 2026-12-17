import json, tempfile, unittest
from pathlib import Path
from icd_consensus_gap import plan, screen, disease_part

W = ' AND ("2021/01/01"[Date - Publication] : "2025/12/31"[Date - Publication])'

def fixture(codes):
    mp = {"rows": [{"code": c, "queries": {"atm": "(x%s)%s" % (c, W), "clean_tiab": '("x%s"[tiab])%s' % (c, W)}} for c in codes]}
    cons = {"rows": [{"code": c, "label": c, "chapter": "I", "status": "robust_multi_method", "agreeing_methods": ["atm", "clean_tiab"]} for c in codes]
            + [{"code": "Z", "label": "Z", "chapter": "I", "status": "discordant_methods", "agreeing_methods": []}]}
    return cons, mp

class ConsensusGapTests(unittest.TestCase):
    def test_only_robust_rows_and_union_query(self):
        cons, mp = fixture("AB")
        p = plan(cons, mp)
        self.assertEqual([r["code"] for r in p["rows"]], ["A", "B"])
        self.assertEqual(p["rows"][0]["disease_query"], '(xA) OR ("xA"[tiab])')
        self.assertEqual(len(p["rows"][0]["queries"]), 13)
        with self.assertRaises(ValueError): disease_part("no date")

    def test_screen_flags_low_technology_rate(self):
        codes = [f"C{i:02}" for i in range(12)]
        cons, mp = fixture(codes)
        p = plan(cons, mp)
        base = {"total": 1000, "2016_2020": 200, "2021_2025": 400, "2026_ytd": 50, "tech_clinical_trial": 20}
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "raw.jsonl"
            with f.open("w") as h:
                for c in codes:
                    for m in p["rows"][0]["queries"]:
                        n = base.get(m, 2 if c == "C00" else 40)
                        h.write(json.dumps({"code": c, "metric": m, "status": "ok", "count": n}) + "\n")
            out = screen(p, [f])
        self.assertEqual(out["summary"]["candidate_gaps"], 8)
        self.assertEqual(out["summary"]["robust_candidates"], 8)
        self.assertTrue(all(g["code"] == "C00" for g in out["robust_candidates"]))

class ZeroNoticeTests(unittest.TestCase):
    def test_zero_notice_rules(self):
        from icd_consensus_gap import zero_notice
        clean = {"status": "query_warning", "count": 0, "warnings": {"phrasesignored": [], "quotedphrasesnotfound": [], "outputmessages": ["No items found."]}}
        self.assertTrue(zero_notice(clean))
        self.assertFalse(zero_notice(dict(clean, warnings={"phrasesignored": ["x"], "quotedphrasesnotfound": [], "outputmessages": ["No items found."]})))
        self.assertFalse(zero_notice(dict(clean, count=3)))

if __name__ == "__main__":
    unittest.main()
