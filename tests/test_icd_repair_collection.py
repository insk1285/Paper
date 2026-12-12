import unittest
from icd_repair_collection import build_plan,queue,summarize,followup,digest,records,BASE_METRICS
from icd_precision_screen import queries
from icd_paper_corpus import hash_text

class RepairCollectionTests(unittest.TestCase):
    def fixture(self):
        alt={"query_base":'"Anemia"[tiab]',"basis":"WHO_label_spelling_variant","source":"WHO_ICD10_label","all_four_queries_new":True}
        m={"snapshot_date":"2026-12-09","source_sha256":"a"}
        q=queries(alt,m["snapshot_date"])
        rows=[{"code":"D64","query":q[k],"metric":k,"query_sha256":hash_text(q[k]),"evidence_status":"new_review_only"} for k in BASE_METRICS]
        alt["query_hashes"]=[r["query_sha256"] for r in rows]
        review={"alternative_baseline_queries":rows,"repair_packets":[{"code":"D64","label":"Anaemia","chapter":"III","prior_status":"baseline_repair_or_discovery","scope_flags":[],"alternatives":[alt]}]}
        return review,m
    def test_one_complete_new_family_only(self):
        r,m=self.fixture()
        p=build_plan(r,m,"h",set(),set())
        self.assertEqual(len(p["rows"]),4)
        self.assertEqual(len(p["codes"]),1)
        self.assertFalse(p["method_dispatch_authorized"])
        h=p["rows"][0]["query_sha256"]
        self.assertEqual(build_plan(r,m,"h",{h},set())["rows"],[])
        r["repair_packets"][0]["scope_flags"]=["scope_review"]
        self.assertEqual(build_plan(r,m,"h",set(),set())["rows"],[])
    def test_shared_cap_and_recovery(self):
        def rows(p,n):return [{"query_sha256":p+str(i)} for i in range(n)]
        out=queue(rows("a",500),rows("b",500),rows("c",200))
        self.assertEqual(len(out),400)
        self.assertEqual({k:sum(t==k for t,_ in out) for k in ("existing","literal","repair")},{"existing":280,"literal":80,"repair":40})
        out=queue(rows("a",500),rows("b",500),rows("c",200),first="c100")
        self.assertEqual(out[0][1]["query_sha256"],"c100")
        self.assertEqual(sum(k=="repair" for k,_ in out),40)
        self.assertEqual(len(queue([],[],rows("c",500))),400)
        with self.assertRaises(ValueError):queue(rows("a",1),[],[],first="x")
    def test_followup_requires_four_consistent_clean_counts(self):
        r,m=self.fixture();p=build_plan(r,m,"h",set(),set())
        rs={x["query_sha256"]:x|{"status":"ok","count":100 if x["metric"]=="total" else 10} for x in p["rows"]}
        state={"repair_records":rs}
        self.assertEqual(summarize(p,state)["technical_pass_codes"],1)
        f=followup(p,state,set(),set(),{}, {})
        self.assertEqual(f["summary"]["held_followup_queries"],33)
        self.assertEqual(f["summary"]["dispatch_authorized"],0)
        rs[p["rows"][0]["query_sha256"]]["status"]="query_warning"
        self.assertEqual(summarize(p,state)["technical_pass_codes"],0)
        self.assertEqual(followup(p,state,set(),set(),{}, {})["queries"],[])
    def test_record_lineage(self):
        r,m=self.fixture();p=build_plan(r,m,"h",set(),set())
        self.assertEqual(records(p,{}),{})
        with self.assertRaises(ValueError):records(p,{"repair_records":{"bad":{}}})
