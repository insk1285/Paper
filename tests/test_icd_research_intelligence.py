import unittest
from icd_paper_structure import extract,summarize
from icd_research_intelligence import question_row,evaluate,build_registry
from icd_question_counts import QUESTIONS
from icd_precision_gap_live import TECH

class ResearchIntelligenceTests(unittest.TestCase):
    def test_structured_cues_not_claims(self):
        r=extract({"abstract_sections":[{"label":"OBJECTIVE","text":"We investigated mortality."},
            {"label":"METHODS","text":"A prospective cohort included 120 patients and 80 controls."},
            {"label":"RESULTS","text":"Higher mortality was reported."}]})
        self.assertEqual(r["explicit_sections"],["methods","objective","results"])
        self.assertIn("cohort",r["method_section_design_cues"])
        self.assertIn("mortality",r["outcome_cues"])
        self.assertEqual({s["count"] for s in r["sample_size_mentions"]},{120,80})
        self.assertFalse(r["study_design_validated"])
        self.assertNotIn("abstract_sections",r)
    def test_missing_and_impossible_intersection(self):
        q="pqtl_mr"
        row={k:{"count":v,"query_sha256":k} for k,v in
             {"recent_total":100,q:5,q+"_component_1":60,q+"_component_2":60}.items()}
        self.assertEqual(question_row("A00",q,{"A00":row})["status"],"hold_inconsistent_intersection")
        row[q]["count"]=None
        self.assertEqual(question_row("A00",q,{"A00":row})["status"],"hold_missing_or_warning")
        row[q]["count"]=30
        self.assertEqual(question_row("A00",q,{"A00":row})["status"],"counts_consistent")
    def test_both_rates_required(self):
        row={"recent_total":1000,"components":[200],"observed":1}
        peers={p:{"recent_total":1000,"components":[200],"observed":100} for p in "ABC"}
        self.assertEqual(evaluate(row,list(peers),peers)["status"],"candidate_gap")
        row["components"]=[1]
        self.assertEqual(evaluate(row,list(peers),peers)["status"],"no_screening_gap")
    def test_all_scope_slots_missing_not_zero(self):
        scope={"codes":[{"code":"A00","label":"A","chapter":"I","track":"disease_mechanism_clinical",
             "scope_basis":"literal_exact_scope","baseline_status":"technical_baseline_pass"}]}
        empty={"comparisons":[]}
        r=build_registry(scope,[{"code":"A00","sampled_pmids":0}],{}, {},empty,empty,[])
        self.assertEqual(len(r["slots"]),len(TECH)+len(QUESTIONS))
        self.assertEqual(r["summary"]["research_ready"],0)
        self.assertTrue(all(x["observed"] is None for x in r["slots"]))
    def test_legacy_cues_are_not_structured(self):
        r=summarize({"1":{"links":[{"code":"A00"}]}},{"1":{"source":"https://pubmed.ncbi.nlm.nih.gov/1/","title":"Study","abstract_available":True}})
        self.assertEqual(r["summary"]["legacy_abstracts_requiring_content_retrieval"],1)
        self.assertEqual(r["summary"]["structured_abstract_records"],0)
