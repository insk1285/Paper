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

class TransferDossierTests(unittest.TestCase):
    def fixture(self,zero=False):
        from icd_research_transfer import build
        def row(c,n,status,q,scope="mapped_provisional"):
            return {"code":c,"technology":"gwas","observed":n,"recent_total":100,"status":status,
                    "metric_source":{"query_sha256":q},"comparison_scope":scope}
        target=row("A",0 if zero else 1,"candidate_gap","qa")|{"expected":20,"ratio":0 if zero else .05,
                "peers":["B"],"same_chapter":{"status":"insufficient_peers","peers":["B"]},"leave_one_out_all_supported":False}
        donor=row("B",20,"no_screening_gap","qb")
        report={"candidate_gaps":[target],"comparisons":[target,donor]}
        registry={"candidates":[{"code":"A","family":"technology","research_type":"gwas","label":"A",
                    "remaining_gates":["manual_paper_overlap_review"],"required_dataset_roles":["discovery"]}]}
        index={"1":{"links":[{"code":"A","query_sha256":"qa"},{"code":"B","query_sha256":"qb"}]},
               "2":{"links":[{"code":"B","query_sha256":"qb"}]},
               "3":{"links":[{"code":"B","query_sha256":"other"}]},
               "4":{"links":[{"code":"A","query_sha256":"context"}]}}
        records={p:{"title":p,"abstract_available":True} for p in index}
        scope={"paper_scope_links":[{"pmid":p,"code":c,"status":"literal_title_anchor_review"} for p,c in [("1","A"),("1","B"),("2","B"),("3","B"),("4","A")]]}
        return build(report,{"candidate_gaps":[],"comparisons":[]},registry,index,records,scope,[],123)
    def test_exact_scope_distinct_and_context(self):
        result=self.fixture()
        d=result["dossiers"][0];p=d["peer_donors"][0]
        self.assertEqual([r["pmid"] for r in d["target_exact_query_references"]],["1"])
        self.assertEqual([r["pmid"] for r in d["target_context_references"]],["4"])
        self.assertEqual([r["pmid"] for r in p["exact_query_references"]],["1","2"])
        self.assertEqual(p["scope_anchored_distinct_abstracts"],1)
        self.assertEqual(result["summary"]["candidates_with_anchored_donor_leads"],1)
        self.assertFalse(d["research_ready"])
        self.assertIn("manual_paper_overlap_review",d["remaining_gates"])
    def test_zero_sample_conflict_not_current_evidence(self):
        d=self.fixture(True)["dossiers"][0]
        self.assertEqual(d["target_exact_query_references"],[])
        self.assertEqual(d["target_zero_sample_conflict_pmids"],["1"])
        self.assertIn("zero_hit_prior_sample_conflict",d["remaining_gates"])
        self.assertNotIn("1",[r["pmid"] for r in d["target_context_references"]])
    def test_all_twenty_templates(self):
        from icd_research_transfer import TEMPLATES
        self.assertEqual(set(TEMPLATES),set(TECH)|set(QUESTIONS))
