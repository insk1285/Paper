import unittest
from icd_atlas_collection import queue,pending,summarize,phenotype_evidence,eligible,append_index

class AtlasCollectionTests(unittest.TestCase):
    def rows(self,p,n):return [{"query_sha256":p+str(i)} for i in range(n)]
    def test_single_shared_cap(self):
        q=queue(self.rows("a",500),self.rows("b",500),self.rows("c",100),self.rows("d",500))
        self.assertEqual(len(q),400)
        self.assertEqual({k:sum(t==k for t,_ in q) for k in ("existing","literal","repair","atlas")},
            {"existing":240,"literal":80,"repair":40,"atlas":40})
        self.assertEqual(q[0][0],"atlas")
        self.assertEqual(len(queue([],[],[],self.rows("d",500))),400)
        q=queue(self.rows("a",500),self.rows("b",500),self.rows("c",100),self.rows("d",500),first="d123")
        self.assertEqual(q[0][1]["query_sha256"],"d123")
        self.assertEqual(sum(k=="atlas" for k,_ in q),40)
        with self.assertRaises(ValueError):queue(self.rows("a",5),[],[],self.rows("a",5))
    def test_dependency_gate(self):
        r={"kind":"special_question","recent_prerequisite":"b"}
        self.assertFalse(eligible(r,{}))
        self.assertFalse(eligible(r,{"b":{"status":"query_warning","count":10}}))
        self.assertFalse(eligible(r,{"b":{"status":"ok","count":0}}))
        self.assertTrue(eligible(r,{"b":{"status":"ok","count":3}}))
    def test_subphenotype_never_added_to_parent_index(self):
        p={"rows":[{"query_sha256":"a","query":"x","code":"A00","kind":"subphenotype","parent_codes":["A00"],"phenotypes":[]}]}
        state={"atlas_records":{"a":{"query_sha256":"a","query":"x","code":"A00","status":"ok","count":1,"sample_pmids":["1"]}}}
        index={};append_index(index,p,state)
        self.assertEqual(index,{})
        self.assertEqual(phenotype_evidence(p,state)["summary"]["unique_sampled_pmids"],1)
        self.assertEqual(phenotype_evidence(p,state)["summary"]["validated_parent_counts"],0)
    def test_old_checkpoint_empty(self):
        self.assertFalse(summarize(None,{})["active"])
        self.assertEqual(pending(None,{}),[])
