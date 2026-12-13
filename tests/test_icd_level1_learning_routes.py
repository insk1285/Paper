import unittest
from icd_level1_learning_routes import route,CRITERIA

class LearningRoutesTest(unittest.TestCase):
    def context(self):
        domains={k:{"source_review_candidate_pmids":[]} for k in ("pathogenesis","molecular_network","molecular_subtype","cross_disease_relationship","unresolved_questions","research_opportunity")}
        return {"code":"A00","label":"Cholera","domain_assessments":domains},{"clinical_trial_counts":{}}
    def test_missing_is_not_absence_or_completion(self):
        k,a=self.context();r=route(k,a,[],[],None,0)
        self.assertEqual(len(r["criteria"]),8)
        self.assertEqual(r["next_route"],"retrieve_and_scope_academic_sources")
        self.assertFalse(r["parent_disease_learning_complete"])
        self.assertFalse(r["validated_novelty"])
    def test_scoped_exit_not_parent_completion(self):
        k,a=self.context();n={"id":"scope","scope":"specific phenotype","disposition":"move_on_existing_overlap","criteria":{c:{"state":"followup_required","finding":"Further review"} for c in CRITERIA}}
        r=route(k,a,[],[],n,0)
        self.assertEqual(r["next_route"],"move_on_existing_overlap")
        self.assertFalse(r["parent_disease_learning_complete"])
        self.assertEqual(r["criteria"]["pathogenesis"]["scope"],"specific phenotype")

if __name__=="__main__":unittest.main()
