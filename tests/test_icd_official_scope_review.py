import unittest
from icd_official_scope_review import exact_anchor,candidate_anchors,safe_synonym_bases,build_review
from icd_mesh_candidates import normalize
class OfficialScopeTests(unittest.TestCase):
    def fixture(self):
        c={"mesh_id":"D1","mesh_label":"Test disorder","concept_id":"M1","concept_label":"Test disorder",
           "preferred_concept":True,"trees":["C10"],"terms":["Test disorder","Test syndrome","TD"]}
        idx={normalize(t):{("D1","M1")} for t in c["terms"]}
        return idx,{("D1","M1"):c}
    def test_only_full_label_anchors_can_yield_synonym(self):
        idx,cs=self.fixture()
        w={"label":"Test disorder","rubrics":[{"kind":"exclusion","text":"Test syndrome","references":[]}],"immediate_subcategories":[]}
        a=candidate_anchors(w,idx,cs)
        self.assertEqual(len(a),1)
        p={"label":w["label"],"scope_flags":[]}
        self.assertEqual([x["term"] for x in safe_synonym_bases(p,a)],["Test syndrome"])
        self.assertEqual(safe_synonym_bases(p|{"scope_flags":["residual"]},a),[])
        w["label"]="Other disorders"
        w["rubrics"][0]["kind"]="inclusion"
        a=candidate_anchors(w,idx,cs)
        self.assertEqual(a[0]["basis"],"WHO_inclusion_term")
        self.assertEqual(safe_synonym_bases(p,a),[])
    def test_multiple_concept_hits_hold(self):
        idx,cs=self.fixture()
        idx["test disorder"].add(("D2","M2"))
        self.assertIsNone(exact_anchor("Test disorder",idx,cs))
    def test_same_concept_alternative_family_and_collision(self):
        idx,cs=self.fixture()
        w={"label":"Test disorder","rubrics":[],"immediate_subcategories":[]}
        p={"code":"A00","label":w["label"],"scope_flags":[],"next_action":"source_synonym_review_required","ontology_status":"unmatched"}
        r={"repair_packets":[p],"held_precision_codes":[]}
        s={"codes":[{"code":"A00"}]}
        m={"snapshot_date":"2026-12-09"}
        out=build_review(m,{"A00":w},idx,cs,r,s,set(),set())
        self.assertEqual(out["summary"]["new_synonym_baseline_queries"],4)
        h=out["synonym_baseline_queries"][0]["query_sha256"]
        self.assertEqual(build_review(m,{"A00":w},idx,cs,r,s,{h},set())["summary"]["new_synonym_baseline_queries"],0)
