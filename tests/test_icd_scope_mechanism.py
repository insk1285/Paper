import unittest
from icd_scope_repair_review import alternatives
from icd_mechanism_evidence import mechanism_registry,special_registry
class ScopeMechanismTests(unittest.TestCase):
    def test_no_qualifier_removal(self):
        row={"label":"Other disorders of lung","non_disease_or_special":False}
        p={"scope_flags":["residual_or_unspecified_scope"],"literal_draft":'"Other disorders of lung"[tiab]'}
        lex={"mesh_candidates":[]};ont={"ontology_mesh_ids":[],"status":"unmatched"}
        self.assertEqual(alternatives(row,p,lex,ont),[])
    def test_literal_tokens_retained_and_held(self):
        row={"label":"Ischaemic heart disease","non_disease_or_special":False}
        p={"scope_flags":[],"literal_draft":'"Ischaemic heart disease"[tiab]'}
        r=alternatives(row,p,{"mesh_candidates":[]},{"ontology_mesh_ids":[],"status":"unmatched"})
        self.assertEqual(len(r),2)
        self.assertTrue(any(x["basis"]=="WHO_label_spelling_variant" for x in r))
        self.assertIn('"heart"[tiab]',next(x["query_base"] for x in r if x["basis"]=="all_literal_tokens_conjunction"))
        self.assertTrue(all("review" in x["review_level"] for x in r))
    def test_ambiguous_ontology_not_descriptor_anchor(self):
        row={"label":"Asthma","non_disease_or_special":False}
        p={"scope_flags":["ontology_or_lexical_conflict"],"literal_draft":'"Asthma"[tiab]'}
        lex={"mesh_candidates":[{"mesh_id":"D1","mesh_label":"Asthma"}]}
        self.assertEqual(alternatives(row,p,lex,{"ontology_mesh_ids":["D2"],"status":"ontology_lexical_conflict"}),[])
    def test_mechanism_evidence_deduplicates_and_never_validates(self):
        manifest={"rows":[{"code":"A00","label":"Cholera","chapter":"I"}]}
        index={"1":{"links":[{"code":"A00"},{"code":"A00"}]}}
        records={"1":{"abstract_available":True,"abstract_mechanism_cues":["inflammation","inflammation"],"abstract_tissue_cues":["gut"]}}
        r=mechanism_registry(manifest,index,records)
        self.assertEqual(r["summary"]["mechanism_cue_slots"],1)
        self.assertEqual(r["summary"]["codes_with_abstracts"],1)
        self.assertEqual(r["summary"]["validated_mechanisms"],0)
        self.assertEqual(next(x for x in r["mechanisms"] if x["mechanism"]=="inflammation")["abstract_cue_pmids"],["1"])
    def test_reserved_no_question_template(self):
        manifest={"rows":[{"code":"U10","label":"Reserved","chapter":"XXII","non_disease_or_special":True}]}
        scope={"codes":[{"code":"U10","scope_flags":["reserved_code_no_disease_query"]}]}
        r=special_registry(manifest,scope,[{"code":"U10","sampled_pmids":0}])
        self.assertEqual(r["summary"]["reserved_definition_slots"],3)
        self.assertTrue(all(x["question_template"] is None for x in r["questions"]))
