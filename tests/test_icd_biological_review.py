import unittest
from icd_biological_review import cue_matches, CUES, gate
from icd_mesh_full_review import exact_hits
class ReviewTests(unittest.TestCase):
    def test_cue_not_mechanism(self):
        r=cue_matches("Inflammatory disease",CUES)
        self.assertEqual([x["tag"] for x in r],["inflammation"])
        self.assertFalse(r[0]["validated"])
        self.assertEqual(cue_matches("Other conditions",CUES),[])
        self.assertEqual(len(CUES),16)
    def test_special_gate(self):
        p={"scope_flags":[],"research_track":"external_cause_prevention_exposure"}
        s,r=gate(p,"mr")
        self.assertEqual(s,"define_biological_endpoint_first")
        self.assertIn("sample_overlap",r)
        s,_=gate(p|{"scope_flags":["reserved_code_no_disease_query"]},"spatial")
        self.assertEqual(s,"reserved_definition_required")
    def test_mesh_evidence_not_validated(self):
        d={"D1":{"mesh_id":"D1","mesh_label":"Anemia"}}
        r=exact_hits({"label":"Anaemia"},{"ontology_mesh_ids":["D1"]},{"anemia":{"D1"}},d)
        self.assertEqual(len(r),1)
        self.assertIn("orthographic_variant_only",r[0]["basis"])
        self.assertFalse(r[0]["validated_mapping"])
