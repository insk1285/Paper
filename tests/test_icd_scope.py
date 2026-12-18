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


class BracketAndParenthesisBaseline(unittest.TestCase):
    def test_trailing_group_becomes_its_own_phrase(self):
        self.assertEqual(icd_scope.label_variants("Leprosy [Hansen disease]"), ["Leprosy", "Hansen disease"])

    def test_inline_group_replaces_the_word_before_it(self):
        self.assertEqual(icd_scope.label_variants("Gestational [pregnancy-induced] hypertension"),
                         ["Gestational hypertension", "pregnancy-induced hypertension"])
        self.assertEqual(icd_scope.label_variants("Essential (primary) hypertension"),
                         ["Essential hypertension", "primary hypertension"])

    def test_joined_conditions_keep_the_stripped_phrase_only(self):
        self.assertEqual(icd_scope.label_variants("Gestational [pregnancy-induced] oedema and proteinuria"),
                         ["Gestational oedema and proteinuria"])

    def test_ordinal_note_is_dropped_and_inclusion_note_keeps_its_term(self):
        self.assertEqual(icd_scope.label_variants("Other disorders of optic [2nd] nerve"),
                         ["Other disorders of optic nerve"])
        self.assertEqual(icd_scope.label_variants("Dentofacial anomalies [including malocclusion]"),
                         ["Dentofacial anomalies", "malocclusion"])

    def test_plural_marker_gives_both_forms(self):
        self.assertEqual(icd_scope.label_variants("Other congenital malformations of limb(s)"),
                         ["Other congenital malformations of limb", "Other congenital malformations of limbs"])

    def test_plain_label_is_returned_unchanged(self):
        self.assertEqual(icd_scope.label_variants("Acute myocarditis"), ["Acute myocarditis"])

    def test_curated_and_held_codes(self):
        self.assertEqual(icd_scope.baseline_terms({"code": "A55", "label": "Chlamydial lymphogranuloma (venereum)"}),
                         {"code": "A55", "status": "curated_term", "terms": ["lymphogranuloma venereum"]})
        held = icd_scope.baseline_terms({"code": "B20", "label": "Human immunodeficiency virus [HIV] disease resulting in infectious and parasitic diseases"})
        self.assertEqual(held["status"], "held_administrative_label")
        self.assertEqual(held["terms"], [])
        self.assertTrue(held["reason"])

    def test_codes_with_no_literal_hits_use_curated_clinical_terms(self):
        """A60, H47, O12 and Q74 returned nothing for every rule-derived phrase."""
        rows = {r["code"]: r for r in json.loads(MANIFEST.read_text(encoding="utf-8"))["rows"]}
        for code, expected in (("A60", "genital herpes"), ("H47", "optic neuropathy"),
                               ("O12", "gestational proteinuria"), ("Q74", "congenital limb malformation")):
            record = icd_scope.baseline_terms(rows[code])
            self.assertEqual(record["status"], "curated_term")
            self.assertEqual(record["terms"][0], expected)
            self.assertNotIn(icd_scope.label_variants(rows[code]["label"])[0], record["terms"])

    def test_every_grouped_disease_label_is_resolved_or_held(self):
        rows = [r for r in json.loads(MANIFEST.read_text(encoding="utf-8"))["rows"]
                if icd_scope.track(r) == "disease"]
        grouped = [r for r in rows if icd_scope.GROUP.search(r["label"])]
        self.assertEqual(len(grouped), 43)
        resolved = [icd_scope.baseline_terms(r) for r in grouped]
        held = [r for r in resolved if r["status"] == "held_administrative_label"]
        self.assertEqual(len(held), 9)
        self.assertEqual(len(resolved) - len(held), 34)
        for record in resolved:
            if record["status"] != "held_administrative_label":
                self.assertTrue(record["terms"])
                for term in record["terms"]:
                    self.assertNotRegex(term, r"[\[\]()]")
