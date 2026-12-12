import unittest
from icd_query_evidence import canonical,classify,audit,plan_count,only_no_items
from icd_precision_gap_live import analyze
from icd_evidence_readout import candidate_packets

Q='("Cholera"[MeSH Terms:noexp] OR "Cholera"[tiab]) AND ("2021/01/01"[Date - Publication] : "2025/12/31"[Date - Publication]) AND (("Mendelian Randomization Analysis"[MeSH Terms] OR "Mendelian randomization"[tiab]))'
T='("Cholera"[MeSH Terms:noexp] OR "Cholera"[Title/Abstract]) AND 2021/01/01:2025/12/31[Date - Publication] AND ("Mendelian Randomization Analysis"[MeSH Terms] OR "Mendelian randomization"[Title/Abstract])'
def row(**changes):
    return {"code":"A00","query":Q,"status":"query_warning","count":0,"warnings":{"outputmessages":["No items found."]},
            "query_errors":{},"sample_pmids":[],"response_sha256":"a"*64,"query_translation":T}|changes

class ZeroEvidenceTests(unittest.TestCase):
    def test_real_response_shape(self):
        self.assertEqual(classify(row()),("zero_hits_exact_translation",0))
        self.assertEqual(classify(row(),allow_zero=False)[1],None)
        self.assertEqual(row()["status"],"query_warning")
    def test_actual_esearch_empty_warning_arrays(self):
        warnings={"phrasesignored":[],"quotedphrasesnotfound":[],"outputmessages":["No items found."]}
        r=row(warnings=warnings)
        self.assertEqual(classify(r),("zero_hits_exact_translation",0))
        self.assertEqual(r["warnings"],warnings)
        self.assertEqual(classify(r,allow_zero=False)[1],None)
        for changes in ({"quotedphrasesnotfound":["Cholera"]},{"phrasesignored":["Cholera"]},
                        {"unknown_warning":[]},{"quotedphrasesnotfound":None},
                        {"phrasesignored":""},{"outputmessages":["No items found.","Other message"]}):
            self.assertIsNone(classify(row(warnings=warnings|changes))[1])
        self.assertIsNone(classify(row(warnings=warnings,query_errors=None))[1])
    def test_duplicate_identical_or_terms_are_idempotent(self):
        self.assertEqual(canonical('("Pulmonary Embolism"[tiab] OR "pulmonary embolism"[Title/Abstract])'),canonical('"pulmonary embolism"[tiab]'))
        self.assertNotEqual(canonical('("Pulmonary Embolism"[MeSH Terms:noexp] OR "pulmonary embolism"[tiab])'),canonical('"pulmonary embolism"[tiab]'))
    def test_documented_field_specific_translation(self):
        self.assertEqual(canonical('proteom*[tiab]'),canonical('"proteom*"[Title/Abstract]'))
        self.assertNotEqual(canonical('pro*[tiab]'),canonical('"pro*"[Title/Abstract]'))
        self.assertNotEqual(canonical('proteom*[tiab]'),canonical('"proteom"[tiab]'))
        self.assertEqual(canonical('"Dysentery, Bacillary"[tiab]'),canonical('"dysentery bacillary"[Title/Abstract]'))
        self.assertNotEqual(canonical('"Dysentery, Bacillary"[MeSH Terms:noexp]'),canonical('"dysentery bacillary"[MeSH Terms:noexp]'))
        self.assertNotEqual(canonical('"drug target"[tiab]'),canonical('"drug-target"[tiab]'))
        self.assertNotEqual(canonical('"Dysentery, Bacillary"[tiab]'),canonical('"bacillary dysentery"[tiab]'))
    def test_other_warnings_and_errors_stay_held(self):
        for changes in ({"warnings":{"outputmessages":["No items found."],"quotedphrasesnotfound":["Cholera"]}},
                        {"query_errors":{"phrasesnotfound":["x"]}},{"count":1},{"sample_pmids":["1"]},
                        {"query_translation":""},{"response_sha256":""},{"status":"source_stop"},
                        {"query_translation":T.replace("[MeSH Terms:noexp]","[MeSH Terms]")},
                        {"query_translation":T.replace('"Mendelian randomization"[Title/Abstract]','randomization[All Fields]')},
                        {"query_translation":T.replace(" OR "," AND ",1)}):
            with self.subTest(changes=changes):self.assertIsNone(classify(row(**changes))[1])
    def test_left_to_right_semantics(self):
        a="a[tiab]";b="b[tiab]";c="c[tiab]"
        self.assertNotEqual(canonical(f"{a} OR {b} AND {c}"),canonical(f"{a} OR ({b} AND {c})"))
        self.assertEqual(canonical(f"({a} OR {b}) AND {c}"),canonical(f"{a} OR {b} AND {c}"))
        self.assertNotEqual(canonical('"alpha beta"[tiab]'),canonical('"alpha-beta"[tiab]'))
    def test_audit_preserves_raw_status(self):
        r=row();a=audit({},{"literal_records":{"h":r}})
        self.assertEqual(a["summary"]["accepted_zero_notices"],1)
        self.assertEqual(a["summary"]["pools"]["literal"]["raw_warnings"],1)
        self.assertEqual(r["status"],"query_warning")
    def test_plan_count_does_not_change_frozen_gate(self):
        from icd_staged_expansion import result_count
        p={"code":"A00","query":Q,"query_sha256":"h","reconciliation_status":"no_archived_match"}
        r={"h":row()}
        self.assertIsNone(result_count(p,{},r))
        self.assertEqual(plan_count(p,{},r),(0,"zero_hits_exact_translation"))
    def test_zero_hit_cannot_attach_prior_samples(self):
        g={"code":"A00","label":"Cholera","technology":"gwas","observed":0,"expected":20,"ratio":0,
           "metric_source":{"query_sha256":"h"},"leave_one_out_all_supported":True,"same_chapter":{"status":"candidate_gap"}}
        idx={"1":{"links":[{"code":"A00","query_sha256":"h","metric":"tech_gwas"}]}}
        r=candidate_packets({"candidate_gaps":[g]},idx,{"1":{"abstract_available":True}})[0]
        self.assertEqual(r["exact_technology_query_pmids"],0)
        self.assertTrue(r["zero_hit_context_review_required"])
