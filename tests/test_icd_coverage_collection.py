import unittest
from icd_coverage_collection import build, activate, restore, pending, summarize, dated, hash_text, eligibility, append_index

class CoverageTests(unittest.TestCase):
    def fixture(self):
        rows=[{"code":"A00","label":"Cholera","chapter":"I","non_disease_or_special":False}]
        rows.extend({"code":str(i),"label":"Special","chapter":"XX","non_disease_or_special":True} for i in range(2089))
        sub={"rows":[{"codes":["A00"],"labels":["Cholera"],"scope_flags":[],"query_sha256":"anchor"}]}
        return sub,[],{"rows":rows},set(),set()
    def test_plan_and_dependencies(self):
        args=self.fixture()
        p=build(*args);s={};activate(s,p)
        self.assertEqual(restore(s,*args),p)
        self.assertEqual(len(p["rows"]),9)
        self.assertEqual(len(pending(p,s,{})),4)
        row=next(r for r in p["rows"] if r["band"]=="recent")
        s["coverage_records"][row["query_sha256"]]={**row,"status":"ok","count":40,"sample_pmids":["123"],"sample_complete":False}
        self.assertEqual(len(pending(p,s,{})),8)
        self.assertEqual(summarize(p,s,{})["returned"],1)
        idx={};append_index(idx,p,s)
        self.assertEqual(set(idx),{"123"})
        self.assertEqual(idx["123"]["links"][0]["kind"],"coverage_discovery")
    def test_overlap_and_holds(self):
        args=self.fixture();p=build(*args)
        recent=next(r for r in p["rows"] if r["band"]=="recent")
        sub,rows,manifest,prior,archive=args
        p2=build(sub,rows,manifest,{recent["query_sha256"]},archive)
        self.assertEqual(len(p2["rows"]),8)
        self.assertEqual(len(p2["overlaps"]),1)
        s={};activate(s,p2)
        source={("A00","q"):{"code":"A00","query":recent["query"],"status":"query_warning","warnings":{"quotedphrasesnotfound":['"Cholera"[tiab]']}}}
        self.assertEqual(pending(p2,s,source),[])
    def test_tampered_plan_rejected(self):
        args=self.fixture();s={};activate(s,build(*args))
        s["coverage_plan"]["rows"][0]["query"]="changed"
        with self.assertRaises(ValueError):restore(s,*args)
    def test_partial_state_rejected(self):
        with self.assertRaises(ValueError):restore({"coverage_records":{}},*self.fixture())
