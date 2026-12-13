import unittest
from icd_priority_scope_triage import normalize,matches,anchors,role_cues
class TestPriorityTriage(unittest.TestCase):
    def test_phrase_boundaries(self):
        self.assertEqual(matches(normalize("Waldenström macroglobulinemia"),["waldenstrom macroglobulinemia"]),["waldenstrom macroglobulinemia"])
        self.assertEqual(matches(normalize("hemophilia B"),["hemophilia a"]),[])
        self.assertEqual(matches(normalize("a non-specific study"),["specific study"]),["specific study"])
    def test_residual_categories_not_generic_anchors(self):
        self.assertEqual(anchors("ZZZ","Other specified disorders"),[])
        self.assertIn("tuberculous meningitis",anchors("A17","Tuberculosis of nervous system"))
    def test_role_overlap(self):
        cues=role_cues({"publication_types":["Randomized Controlled Trial"]},normalize("Post-hoc biomarker analysis"),normalize("gene expression"))
        self.assertIn("randomized_trial_candidate",cues)
        self.assertIn("nested_or_followup_candidate",cues)
        self.assertIn("mechanistic_or_marker_candidate",cues)
if __name__=="__main__":unittest.main()
