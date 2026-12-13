import unittest
from icd_clinical_mechanism_landscape import drug_index,resolve,disease_index,disease_resolve,stop_cues
class LandscapeTests(unittest.TestCase):
    def test_drug_identity(self):
        d=[{"id":"A","name":"drug a","synonyms":[{"label":"alias","source":"ChEMBL"}],"tradeNames":[]},{"id":"B","name":"other","synonyms":[{"label":"alias","source":"ChEMBL"}],"tradeNames":[]}]
        idx,ds=drug_index(d)
        self.assertEqual(resolve("DRUG A",idx,ds)["unique_drug_id"],"A")
        self.assertEqual(resolve("alias",idx,ds)["status"],"ambiguous_name")
        self.assertEqual(resolve("Placebo",idx,ds)["status"],"nonasset_or_control")
        self.assertEqual(resolve("drug a + other",idx,ds)["status"],"unresolved_name")
    def test_disease_scope(self):
        m=[{"code":"C61","non_disease_or_special":False},{"code":"Z00","non_disease_or_special":True}]
        d=[{"id":"MONDO_1","name":"Prostate cancer","dbXRefs":["ICD10CM:C61","ICD10WHO:Z00"],"exactSynonyms":["cancer of prostate"]},
           {"id":"MONDO_2","name":"Other subtype","dbXRefs":["ICD10WHO:C61.1"],"exactSynonyms":[]},
           {"id":"MONDO_3","name":"Healthy","dbXRefs":["ICD10WHO:C61"],"exactSynonyms":[]}]
        i,t=disease_index(d,m,[])
        r=disease_resolve("Cancer of prostate",i,t)
        self.assertEqual(r["unique_code_candidate"],"C61")
        self.assertEqual(r["code_candidates"][0]["basis"],"non_who_or_unspecified_xref_candidate")
        self.assertTrue(disease_resolve("Other subtype",i,t)["code_candidates"][0]["basis"].endswith("child_to_parent_context"))
        self.assertEqual(disease_resolve("healthy",i,t)["status"],"healthy_label")
    def test_stop_cues(self):
        self.assertEqual(stop_cues(None),["reason_missing"])
        self.assertEqual(stop_cues("Recruitment difficulty, funding"),["recruitment_or_enrollment","funding_or_business"])
        self.assertEqual(stop_cues("No safety concern; business decision"),["safety_or_toxicity","funding_or_business"])
        self.assertEqual(stop_cues("Other reason"),["other_or_unclear"])
if __name__=="__main__": unittest.main()
