import unittest
from icd_clinical_pipeline import disease_index, extract, load, MANIFEST, SCHEMES, REVIEWS, CROSSWALK, split_criteria

class ClinicalPipelineTest(unittest.TestCase):
    def setUp(self):
        self.manifest=load(MANIFEST)
        self.reviews=load(REVIEWS)
        self.index=disease_index(self.manifest,load(SCHEMES),self.reviews,load(CROSSWALK))
    def test_scope(self):
        self.assertEqual(len(self.manifest["rows"]),2090)
        self.assertEqual(sum(not r["non_disease_or_special"] for r in self.manifest["rows"]),1298)
        self.assertIn(("M32","curated_scope_alias_candidate"),self.index["refractory systemic lupus erythematosus"])
    def test_mesh_candidate_only(self):
        self.assertIn(("M32","registry_mesh_concordant_candidate"), self.index["mesh:D008180"])
        self.assertNotIn(("N18","registry_mesh_ontology_lexical_conflict"), self.index.get("mesh:D051436",set()))
        self.assertIn(("C34","existing_seed_query_alias_candidate"),self.index["lung cancer"])
    def test_trial_roles_and_unknown(self):
        s={"hasResults":False,"protocolSection":{"identificationModule":{"nctId":"NCT12345678","briefTitle":"Trial"},"statusModule":{"overallStatus":"TERMINATED","whyStopped":"Recruitment difficulty"},"sponsorCollaboratorsModule":{"leadSponsor":{"name":"University","class":"OTHER"},"collaborators":[{"name":"Company","class":"INDUSTRY"}]},"conditionsModule":{"conditions":["not a real mapped disease"]},"eligibilityModule":{"eligibilityCriteria":"Inclusion Criteria:\nAdults\nExclusion Criteria:\nKRAS mutation"},"armsInterventionsModule":{"armGroups":[{"label":"A","type":"EXPERIMENTAL"},{"label":"B","type":"PLACEBO_COMPARATOR"}],"interventions":[{"name":"test drug","type":"DRUG","armGroupLabels":["A"]},{"name":"placebo","type":"DRUG","armGroupLabels":["B"]}]}}}
        r=extract(s,self.index,{})
        self.assertEqual(r["mapping_status"],"unmapped_review_required")
        self.assertEqual(r["reported_industry_roles"],[{"name":"Company","role":"collaborator"}])
        self.assertEqual(r["why_stopped_reported"],"Recruitment difficulty")
        self.assertFalse(r["clinical_success_validated"])
        self.assertFalse(r["novelty_validated"])
        self.assertEqual(r["gap_questions"],[])
        self.assertTrue(r["therapeutic_intervention_leads"][0]["experimental_arm_link"])
        self.assertFalse(r["therapeutic_intervention_leads"][1]["experimental_arm_link"])
        self.assertEqual(r["context_cues"][0]["field"],"eligibility_exclusion")
    def test_origin_temporal_roles(self):
        for review in self.reviews["reviews"]:
            self.assertFalse(review["novelty_validated"])
            self.assertFalse(review["causal_attribution_validated"])
            for s in review["sources"]:
                self.assertTrue(s["url"].startswith("https://"))
                if s["temporal_role"] in ("pre_start","pre_start_registration"):
                    self.assertLessEqual(s["date"],review["trial_start"])
    def test_criteria(self):
        self.assertEqual(split_criteria("Inclusion Criteria:\nA\nExclusion Criteria:\nB")[-1],("eligibility_exclusion","B"))

if __name__=="__main__": unittest.main()
