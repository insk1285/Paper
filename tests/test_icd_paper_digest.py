import unittest
from icd_paper_digest import record_digest,disease_digest,candidate_digest

class PaperDigestTests(unittest.TestCase):
    def test_pending_metadata_not_invented(self):
        x=record_digest("1",{"links":[{"code":"A00"}],"archived_titles":["Title"]},None,{},None)
        self.assertEqual(x["status"],"metadata_pending")
        self.assertEqual(x["method_cues"],[])
        self.assertFalse(x["validated_study_claim"])
    def test_anchor_gate_and_no_claims(self):
        i={"links":[{"code":"A00"},{"code":"A01"}]}
        r={"title":"Study","abstract_available":True,"abstract_mechanism_cues":["inflammation"],"research_structure":{"status":"section_cues_extracted","design_cues":["cohort"],"sample_size_mentions":[{"count":30,"interpretation":"mention_not_confirmed_cohort_size"}]}}
        x=record_digest("1",i,r,{("1","A00"):{"status":"literal_title_anchor_review"},("1","A01"):{"status":"query_link_only_scope_unresolved"}},None)
        a=disease_digest({"code":"A00","label":"A","chapter":"I","track":"disease_mechanism_clinical"},["1"],{"1":x},{})
        b=disease_digest({"code":"A01","label":"B","chapter":"I","track":"disease_mechanism_clinical"},["1"],{"1":x},{})
        self.assertEqual(a["anchored_abstract_digest_pmids"],1)
        self.assertEqual(a["cue_tables_anchored_abstracts"]["mechanism_cues"][0]["paper_count"],1)
        self.assertEqual(b["cue_tables_anchored_abstracts"]["mechanism_cues"],[])
        self.assertFalse(a["validated_mechanism"])
        self.assertIn("confirmation",x["digest_text"])
    def test_donor_is_not_target(self):
        r={"pmid":"1","scope_anchored":True,"abstract_available":True}
        x=candidate_digest({"code":"A00","label":"A","research_type":"mr","observed":0,"expected":5,"target_exact_query_references":[r],"peer_donors":[{"code":"B00","exact_query_references":[r|{"also_linked_to_target":True},{"pmid":"2","scope_anchored":True,"abstract_available":True}]}]}, {})
        self.assertEqual(len(x["target_exact_anchored_abstract_references"]),1)
        self.assertEqual([r["reference"]["pmid"] for r in x["donor_method_review_references"]],["2"])
        self.assertFalse(x["validated_novelty"])

    def test_source_reviewed_supplement_is_not_a_query_sample(self):
        index={"links":[{"code":"A00"}]}
        record={"abstract_available":True,"research_structure":{"status":"section_cues_extracted"}}
        scopes={("1","A00"):{"status":"reviewed_context_not_primary_scope"},("1","A01"):{"status":"source_reviewed_study_scope"}}
        x=record_digest("1",index,record,scopes,None,["A01"])
        self.assertEqual(x["codes"],["A00"])
        self.assertEqual(x["source_reviewed_additional_codes"],["A01"])
        d=disease_digest({"code":"A01","label":"B","chapter":"I","track":"disease_mechanism_clinical"},[],{"1":x},{},["1"])
        self.assertEqual(d["sampled_pmids"],0)
        self.assertEqual(d["source_reviewed_additional_abstract_digests"],1)
