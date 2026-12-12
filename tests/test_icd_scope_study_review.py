import unittest
from icd_disease_scope_review import build
from icd_repair_followup_collection import exact_spelling,build as followup_build,pending,summarize

class ScopeStudyTests(unittest.TestCase):
    def test_context_is_not_primary_and_raw_provenance_unchanged(self):
        manifest={"rows":[{"code":"E11","label":"Type 2 diabetes mellitus","chapter":"IV","non_disease_or_special":False},{"code":"C50","label":"Malignant neoplasm of breast","chapter":"II","non_disease_or_special":False}]}
        idx={"1":{"links":[{"code":"E11"}]}}
        papers={"1":{"title":"Breast cancer prognosis","source":"https://pubmed.ncbi.nlm.nih.gov/1/","mesh":[]}}
        sub={"reference_schemes":[],"paper_evidence":[{"pmid":"1","query_linked_codes":["E11"],"typing_sections":[{"axis_cues":["germline"]}],"study_local_cluster_labels":[]}]}
        refs=[{"pmid":"1","target_codes":["C50"],"context_codes":["E11"],"scope":"review","source":"https://pubmed.ncbi.nlm.nih.gov/1/"}]
        out=build(manifest,idx,papers,sub,{"labels":[]},{"mechanisms":[]},refs,[])
        self.assertEqual(out["summary"]["source_reviewed_primary_pairs"],1)
        self.assertEqual(out["subtype_paper_dossiers"][0]["scope_anchored_codes"],["C50"])
        self.assertEqual(idx["1"]["links"],[{"code":"E11"}])
        self.assertEqual(out["summary"]["validated_category_equivalence"],0)
    def test_spelling_only(self):
        c={"code":"D51","label":"Vitamin B12 deficiency anaemia","basis":"WHO_label_spelling_variant","scope_flags":[],"mapping_validated":False,"query_base":'"Vitamin B12 deficiency anemia"[tiab]',"chapter":"III"}
        self.assertTrue(exact_spelling(c))
        self.assertFalse(exact_spelling(c|{"basis":"all_literal_tokens_conjunction"}))
        self.assertFalse(exact_spelling(c|{"query_base":'"anemia"[tiab]'}))
        repair={"codes":[c,c|{"code":"D52","basis":"all_literal_tokens_conjunction"}],"rows":[],"snapshot_date":"2026-12-09"}
        p=followup_build(repair,set(),set())
        self.assertEqual(p["codes"],["D51"])
        self.assertEqual(len(p["rows"]),33)
        self.assertEqual(pending(p,repair,{"repair_followup_records":{}}),[])
        self.assertEqual(summarize(p,repair,{"repair_followup_records":{}})["held_remaining"],33)
