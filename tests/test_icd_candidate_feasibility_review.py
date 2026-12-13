import tempfile, json, unittest
from pathlib import Path
from icd_candidate_feasibility_review import build
class FeasibilityReviewTest(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.p=Path(self.temp.name)
        self.c={"code":"M41","label":"Scoliosis","research_type":"single_cell","same_chapter_status":"candidate_gap","leave_one_out_supported":True,"method_cue_supported_leads":1}
        self.source={"id":"GSE-test","source_url":"https://example.org/data","evidence_kind":"patient_matching_assay","access_status":"public_registry_record","files_downloaded":False,"independence_verified":False}
        self.r={"code":"M41","research_type":"single_cell","decision":"audit","sources":[self.source],"prior_studies":[],"analysis_ready":False,"validated_novelty":False}
        self.reg={"source_run":1,"reviews":[self.r]}
    def fixture(self,run=1,candidates=None):
        rows=[self.c] if candidates is None else candidates
        deep=self.p/"deep";deep.mkdir(exist_ok=True)
        for p,o in [(self.p/"summary.json",{"source_run":run}),(deep/"summary.json",{"source_run":run,"candidate_briefs":len(rows)}),(deep/"candidate_deep_digest.json",rows)]:
            p.write_text(json.dumps(o),encoding="utf-8")
        return build(self.p,deep,self.reg)
    def test_registry_not_analysis_ready(self):
        s,rows,_=self.fixture()
        self.assertEqual(s["current_snapshot_priority_reviews"],1)
        self.assertEqual(s["direct_patient_assay_registry_leads"],1)
        self.assertFalse(rows[0]["analysis_ready"])
    def test_new_snapshot_requires_recheck(self):
        s,rows,_=self.fixture(run=2)
        self.assertEqual(s["priority_reviews_recheck_required"],1)
        self.assertEqual(s["current_snapshot_priority_reviews"],0)
    def test_reject_missing_pinned_review(self):
        self.reg["reviews"]=[]
        with self.assertRaises(ValueError):self.fixture()
    def test_reject_fabricated_file_verification(self):
        self.source["files_downloaded"]=True
        with self.assertRaises(ValueError):self.fixture()
    def test_scope_changed_not_promoted(self):
        s,rows,_=self.fixture(run=2,candidates=[self.c|{"same_chapter_status":"no_screening_gap"}])
        self.assertEqual(s["priority_gate_candidates"],0)
        self.assertEqual(rows[0]["review_status"],"reviewed_candidate_no_longer_meets_gate")
    def test_model_is_not_patient_data(self):
        self.source["evidence_kind"]="model_matching_assay"
        s,_,_=self.fixture()
        self.assertEqual(s["direct_patient_assay_registry_leads"],0)

    def test_snapshot_bound_supplement_does_not_change_historical_replay(self):
        supplement=self.r|{"code":"M42","review_source_run":2}
        self.reg["supplemental_reviews"]=[supplement]
        s,_,_=self.fixture(run=1)
        self.assertEqual(s["supplemental_review_entries"],0)
        s,rows,_=self.fixture(run=2,candidates=[self.c,self.c|{"code":"M42"}])
        self.assertEqual(s["current_snapshot_priority_reviews"],1)
        self.assertEqual(s["priority_reviews_recheck_required"],1)
        self.assertEqual(s["supplemental_review_entries"],1)
