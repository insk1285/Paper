import unittest
from icd_development_evidence_reassessment import paper_roles, reviewed_trials, source_pmids, POLICY
from icd_clinical_pipeline import load

class DevelopmentEvidenceTests(unittest.TestCase):
    def test_core_candidate_and_extension(self):
        l={"nct_id":"NCT12345678","title":"Randomized clinical trial","publication_types":["Randomized Controlled Trial"]}
        rec={"registered_nct_ids":["NCT12345678"],"abstract_sections":[{"label":"METHODS","text":"Primary endpoint was a clinical outcome."},{"label":"RESULTS","text":"Findings."}]}
        self.assertEqual(paper_roles(l,rec)["route"],"single_nct_structured_result_candidate")
        self.assertEqual(paper_roles(l,{**rec,"registered_nct_ids":["NCT12345678","NCT87654321"]})["route"],"multiple_nct_attribution_review")
        self.assertEqual(paper_roles({**l,"title":"Open-label extension study"},rec)["route"],"secondary_extension_or_interim_review")
        self.assertEqual(paper_roles({**l,"title":"Trial protocol for randomized study"},rec)["route"],"protocol_or_design_not_outcome")
        self.assertEqual(paper_roles(l,{})["route"],"abstract_not_available")
        self.assertEqual(paper_roles(l,{**rec,"registered_nct_ids":["NCT87654321"]})["route"],"no_exact_nct_in_abstract_or_accession")
    def test_review_or_secondary_not_primary(self):
        l={"nct_id":"NCT12345678","title":"Subgroup analysis","publication_types":["Randomized Controlled Trial"]}
        rec={"registered_nct_ids":["NCT12345678"],"abstract_sections":[{"category":"RESULTS","text":"Primary endpoint measured."}]}
        self.assertEqual(paper_roles(l,rec)["route"],"secondary_extension_or_interim_review")
        self.assertEqual(paper_roles({**l,"publication_types":["Retracted Publication"]},rec)["route"],"correction_or_retraction_review")
    def test_scope_and_reassessment(self):
        r={"nct_id":"NCT12345678","source_trials":["NCT87654321","bad"],"sources":[{"url":"https://pubmed.ncbi.nlm.nih.gov/1234/"}]}
        self.assertEqual(reviewed_trials(r),["NCT12345678","NCT87654321"])
        self.assertEqual(source_pmids(r),{"1234"})
        p=load(POLICY)
        self.assertEqual(len(p["source_attributions"]),len({(r["pmid"],r["nct_id"]) for r in p["source_attributions"]}))
        self.assertTrue(all(not r["novelty_validated"] and not r["research_ready"] for r in p["appraisals"]))
        self.assertTrue(any(r["role"]=="extension_mentioned_not_core_outcome" for r in p["source_attributions"]))
if __name__=="__main__":unittest.main()
