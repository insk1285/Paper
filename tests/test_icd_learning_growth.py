import unittest
from icd_learning_growth import compare

def fixture(run,ids,statuses,hashes=None):
    slots=[{"code":str(i),"family":"technology","research_type":"gwas","screen_status":s,
        "comparison_scope":"mapped","exact_query_sha256":(hashes or {}).get(i,str(i)),
        "observed":1,"expected":20,"ratio":.05,"conditional_ratio":None} for i,s in enumerate(statuses)]
    papers={p:{"abstract":True,"structured":True,"mechanism":False,"limitation":False,
        "subtype_extracted":False,"typing_cues":False} for p in ids}
    return {"schema":1,"source_run":run,"pmids":ids,"papers":papers,"linked_codes":["A"],"anchored_pairs":[],
        "slots":slots,"dossiers":[r|{"donor_method_review_leads":1,"target_scope_anchored_abstracts":1,
          "dataset_ids":[]} for r in slots if r["screen_status"]=="candidate_gap"]}

class LearningGrowthTests(unittest.TestCase):
    def test_turnover_even_if_net_zero(self):
        a=fixture(1,["1","2"],["candidate_gap","no_screening_gap","candidate_gap"])
        b=fixture(2,["2","3"],["no_screening_gap","candidate_gap","candidate_gap"],{2:"new"})
        r=compare(b,a)
        self.assertEqual(r["metrics"]["candidates"],{"previous":2,"current":2,"added":1,"removed":1,"retained":1,"net":0})
        self.assertEqual(r["candidate_event_counts"],{"exited":1,"entered":1,"retained_changed_query_review":1})
        self.assertEqual(r["metrics"]["pmids"]["added"],1)
        self.assertEqual(r["metrics"]["pmids"]["removed"],1)
    def test_scope_change_rejected(self):
        with self.assertRaises(ValueError):
            compare(fixture(2,[],["candidate_gap"]),fixture(1,[],[]))
    def test_missing_previous_not_zero(self):
        r=compare(fixture(2,["1"],["candidate_gap"]))
        self.assertEqual(r["status"],"no_comparable_previous_checkpoint")
        self.assertNotIn("metrics",r)
    def test_enrichment_and_backfill_separate(self):
        a=fixture(1,["1"],["no_screening_gap"])
        b=fixture(2,["1","2"],["no_screening_gap"])
        a["papers"]["1"]["structured"]=False
        r=compare(b,a)
        self.assertEqual(r["metrics"]["enriched"]["added"],1)
        self.assertEqual(r["metrics"]["structured"]["added"],2)
        self.assertEqual(r["structured_backfill_existing_pmids"],["1"])
    def test_scope_anchors_and_same_query(self):
        a=fixture(1,["1"],["candidate_gap"])
        b=fixture(2,["1"],["candidate_gap"])
        a["anchored_pairs"]=[["1","A"]];b["anchored_pairs"]=[["1","A"],["1","B"]]
        r=compare(b,a)
        self.assertEqual(r["metrics"]["anchored_paper_code_pairs"]["added"],1)
        self.assertEqual(r["candidate_event_counts"],{"retained_same_query":1})
