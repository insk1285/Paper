import json
import unittest
from pathlib import Path
import icd_scope

MANIFEST = Path("migration/evidence/48265583773/full-icd-manifest/manifest.json")


class ScopeV2Tests(unittest.TestCase):
    def setUp(self):
        self.rows = json.loads(MANIFEST.read_text(encoding="utf-8"))["rows"]
        self.by = {r["code"]: r for r in self.rows}

    def test_pinned_inventory_counts(self):
        self.assertEqual(icd_scope.check_counts(self.rows),
                         {"categories": 2090, "placeholders": 37, "active": 2053, "disease": 1302, "special": 751})

    def test_covid_group_is_disease_and_searchable(self):
        for code in ("U04", "U07", "U09", "U10"):
            self.assertEqual(icd_scope.track(self.by[code]), "disease")
        self.assertEqual(icd_scope.search_label(self.by["U07"]), "COVID-19")
        self.assertFalse(icd_scope.is_placeholder(self.by["U07"]))
        self.assertEqual(icd_scope.track(self.by["U08"]), "special")

    def test_placeholders_are_only_empty_u_codes(self):
        placeholders = sorted(r["code"] for r in self.rows if icd_scope.is_placeholder(r))
        self.assertEqual(placeholders, [f"U{n}" for n in range(13, 50)])

    def test_manifest_row_is_not_mutated(self):
        row = dict(self.by["U07"])
        out = icd_scope.corrected(row)
        self.assertEqual(row, self.by["U07"])
        self.assertEqual((out["label"], out["who_label"], out["non_disease_or_special"]),
                         ("COVID-19", "Emergency use of U07", False))

    def test_myositis_records_use_m33(self):
        root = Path("research/icd")
        text = "".join(p.read_text(encoding="utf-8") for p in root.glob("*.json"))
        self.assertNotIn('"target_codes": [\n        "M60"', text)
        batch = json.loads((root / "question_level_evidence_review_batch09.json").read_text(encoding="utf-8"))
        design = [d for d in batch["designs"] if d["id"] == "iim_ifn_regeneration"][0]
        self.assertEqual(design["code"], "M33")
        for name in ("priority_candidate_feasibility_reviews.json", "qualitative_evidence_appraisals.json"):
            data = json.loads((root / name).read_text(encoding="utf-8"))
            records = [r for v in data.values() if isinstance(v, list) for r in v
                       if isinstance(r, dict) and r.get("code") == "M60"]
            self.assertTrue(records)
            self.assertTrue(all(r["icd_scope_correction"]["assigned_icd_codes"] == ["M33", "G72.4"] for r in records))


if __name__ == "__main__":
    unittest.main()
