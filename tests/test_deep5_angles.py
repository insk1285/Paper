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


if __name__ == "__main__":
    unittest.main()
