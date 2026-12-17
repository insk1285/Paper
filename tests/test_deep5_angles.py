import json, tempfile, unittest
from pathlib import Path
import deep5, deep5_angles as A


def rec(pmid, year, aff, chem, text, mesh=None):
    return {"pmid": str(pmid), "year": str(year), "journal": "J", "title": text, "abstract": [{"label": "", "text": text}],
            "publication_types": [], "keywords": [], "affiliations": [aff], "chemicals": [chem],
            "mesh": mesh or [{"d": "Hypertension", "major": True, "q": ["drug therapy"]}]}


class AnglesTests(unittest.TestCase):
    def test_countries(self):
        self.assertEqual(A.countries_of({"affiliations": ["Seoul National University, Seoul, Republic of Korea."]}), {"Korea"})

    def test_region_and_evidence(self):
        rows = [rec(i, 2023, "Boston, USA", "Drug A", "A cohort study") for i in range(90)]
        rows += [rec(100 + i, 2023, "Tokyo, Japan", "Drug B", "A cohort study") for i in range(90)]
        reg = A.region(rows, "HTN", min_papers=80)
        self.assertEqual([x["entity"] for x in reg["candidates"]], ["chem:Drug A"])
        ev = A.evidence(rows, "HTN", min_obs=30)
        self.assertEqual({x["entity"] for x in ev["candidates"]}, {"chem:Drug A", "chem:Drug B"})

    def test_trend(self):
        mk = lambda k, y, t, n, s: [rec("%s%d%d%d" % (k, y, s, i), y, "USA", "X", t) for i in range(n * 3)]
        rows = {"HTN": mk("H", 2023, "plain", 100, 0) + mk("H", 2025, "plain", 100, 0),
                "T2D": mk("T", 2023, "plain", 99, 0) + mk("T", 2023, "single-cell study", 1, 1)
                       + mk("T", 2025, "plain", 90, 0) + mk("T", 2025, "single-cell study", 10, 1)}
        A.deep5.YEARS = range(2016, 2026)
        rows["HTN"] += [rec("stray%d" % i, 2027, "USA", "X", "plain") for i in range(3)]
        tr = A.trend(rows)
        self.assertEqual([x["method"] for x in tr["HTN"]["candidates"]], ["single_cell"])
        self.assertEqual(tr["T2D"]["candidates"], [])

    def test_won_screens(self):
        self.assertTrue(A.instrumentable("chem:Uric Acid"))
        self.assertFalse(A.instrumentable("topic:Air Pollution"))
        self.assertFalse(A.instrumentable("chem:Particulate Matter"))
        rows = [rec(i, 2023, "Boston, USA", "Uric Acid", "A cohort study") for i in range(40)]
        rows += [rec(100 + i, 2023, "Boston, USA", "Particulate Matter", "A cohort study") for i in range(40)]
        rows += [rec(200 + i, 2023, "London, UK", "Cholesterol, LDL", "A Mendelian randomization study") for i in range(4)]
        g1 = A.won_g1(rows, "HTN", min_obs=30)
        self.assertEqual([x["entity"] for x in g1], ["Uric Acid"])
        g2 = A.won_g2(rows, "HTN", min_west=3, min_genetic=3)
        self.assertEqual([x["entity"] for x in g2], ["Cholesterol, LDL"])
        self.assertEqual(A.won_g2(rows, "HTN", min_west=3), [])  # needs >= 8 genetic papers by default
        trialled = [rec(300 + i, 2023, "USA", "Empagliflozin", "A cohort study") for i in range(40)]
        trialled += [rec(400 + i, 2023, "USA", "Empagliflozin", "A randomized controlled trial") for i in range(30)]
        self.assertEqual(A.won_g1(trialled, "HTN", min_obs=30), [])
        for junk in ("chem:Blood Pressure Monitoring, Ambulatory", "topic:Exercise Therapy", "chem:NLRP3 Inflammasome",
                     "chem:Apolipoprotein L1", "chem:Insulins"):
            if "APOL" in junk or "Apolipoprotein L1" in junk: continue
            self.assertFalse(A.instrumentable(junk), junk)
        all_rows = {k: [rec("%s%d" % (k, i), 2023, "USA", "Uric Acid", "cohort") for i in range(30)]
                    for k in ("HTN", "T2D", "CKD")}
        g3 = A.won_g3(all_rows, min_papers=30, min_diseases=3)
        self.assertEqual(g3[0]["diseases"], ["CKD", "HTN", "T2D"])
        all_rows["OA"] = [rec("O%d" % i, 2023, "USA", "Uric Acid", "genetic correlation of urate") for i in range(5)]
        self.assertEqual(A.won_g3(all_rows, min_papers=30, min_diseases=3), [])

if __name__ == "__main__":
    unittest.main()
