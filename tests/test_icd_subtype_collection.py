import unittest
from icd_subtype_collection import queue,append_index,evidence,groups,pending,summarize,make_query
from icd_abstract_backfill import choose_mixed
class SubtypeCollector(unittest.TestCase):
    def rows(self,p,n):return [{"query_sha256":p+str(i)} for i in range(n)]
    def test_shared_budget(self):
        lists=[self.rows(p,500) for p in "abcde"]
        q=queue(*lists)
        self.assertEqual(len(q),400)
        self.assertEqual({k:sum(t==k for t,_ in q) for k in ("existing","literal","repair","atlas","subtype")},
            {"existing":200,"literal":80,"repair":40,"atlas":40,"subtype":40})
        self.assertEqual(q[0][0],"subtype")
        self.assertEqual(len(queue([],[],[],[],lists[4])),400)
        self.assertEqual(queue(*lists,first="e123")[0][1]["query_sha256"],"e123")
        self.assertEqual(queue(*lists,first="a123")[0][1]["query_sha256"],"a123")
        with self.assertRaises(ValueError):queue(lists[0],[],[],[],lists[0])
        self.assertEqual(sum(k=="existing" for k,_ in queue(*lists[:4],[])),240)
    def test_provisional_sample_link_and_evidence(self):
        p={"rows":[{"query_sha256":"h","query":"q","code":"A00","codes":["A00"],"metric":"molecular_typing_literature_co_mentions","chapter":"I"}]}
        state={"subtype_records":{"h":{"query_sha256":"h","query":"q","code":"A00","status":"ok","count":1,"sample_pmids":["123"],"sample_complete":True}}}
        idx={};append_index(idx,p,state)
        self.assertEqual(idx["123"]["links"][0]["kind"],"molecular_subtype_discovery")
        out=evidence(p,state)
        self.assertEqual(out["summary"]["unique_sampled_pmids"],1)
        self.assertEqual(out["summary"]["validated_subtype_assignments"],0)
        self.assertEqual(groups(p,state)[0]["pmids"],["123"])
        self.assertEqual(pending(p,state),[])
        self.assertFalse(summarize(None,{})["active"])
    def test_mixed_pmid_budget(self):
        index={str(i):{"links":[],"archived_titles":[]} for i in range(1,801)}
        rec={str(i):{"abstract_available":True,"abstract_sha256":"a"} for i in range(1,201)}
        groups=[{"pmids":[str(i) for i in range(201,301)]}]
        selected,s=choose_mixed(index,rec,{}, {},[],discovery_groups=groups)
        self.assertEqual(len(selected),400)
        self.assertEqual(len(set(selected)),400)
        self.assertEqual(s["selected_backfill_pmids"],80)
        self.assertEqual(s["reserved_subtype_discovery_pmids"],40)
        self.assertEqual(s["selected_exact_candidate_pmids"],0)
    def test_qualifiers_not_stripped(self):
        self.assertIn('"Malignant neoplasm of stomach"[tiab]',make_query("Malignant neoplasm of stomach"))
