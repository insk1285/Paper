import unittest
from icd_abstract_backfill import choose_mixed,apply_record,eligible_backfill,progress
from icd_balanced_query_order import order_method_bundles
class BroadScopeTests(unittest.TestCase):
    def test_shared_budget(self):
        index={str(i):{"links":[],"archived_titles":[]} for i in range(1,801)}
        records={str(i):{"abstract_available":True,"abstract_sha256":"a"} for i in range(1,201)}
        chosen,s=choose_mixed(index,records,{}, {},[])
        self.assertEqual(len(chosen),400)
        self.assertEqual(s["selected_backfill_pmids"],80)
        self.assertEqual(s["selected_new_pmids"],320)
        self.assertEqual(len(set(chosen)),400)
    def test_backfill_preserves_original(self):
        old={"pmid":"1","title":"original","abstract_available":True,"abstract_sha256":"a"}
        records={"1":old};holds={}
        new={"pmid":"1","title":"changed title","abstract_available":True,"abstract_sha256":"a","research_structure":{"status":"section_cues_extracted","molecular_subtyping":{"version":1,"status":"abstract_cues_extracted"}}}
        apply_record(records,holds,new)
        self.assertEqual(records["1"]["title"],"original")
        self.assertEqual(progress(records,holds)["structured_abstract_records"],1)
        self.assertEqual(eligible_backfill(records,holds),set())
    def test_changed_content_held(self):
        records={"1":{"abstract_available":True,"abstract_sha256":"a"}};holds={}
        apply_record(records,holds,{"pmid":"1","abstract_sha256":"b","abstract_available":True,"research_structure":{"status":"section_cues_extracted","molecular_subtyping":{"version":1,"status":"abstract_cues_extracted"}}})
        self.assertEqual(records["1"]["abstract_sha256"],"a")
        self.assertEqual(set(holds),{"1"})
        self.assertEqual(eligible_backfill(records,holds),set())
    def test_order_balances_chapters_without_inventory_change(self):
        rows=[{"code":c,"query":m,"query_sha256":c+m,"metrics":[m]} for c in ["A01","A02","A03","A04","A05","B01","B02","B03","B04","B05"] for m in ["precision:tech_gwas","precision:tech_clinical_trial"]]
        ch={r["code"]:r["code"][0] for r in rows}
        result=order_method_bundles(rows,rows,{},ch)
        self.assertEqual(len(result),len(rows))
        self.assertEqual(result[0]["metrics"],["precision:tech_clinical_trial"])
        self.assertEqual(result[8]["code"],"B01")
        pending=[r for r in rows if r["query_sha256"]!="B05precision:tech_gwas"]
        result=order_method_bundles(pending,rows,{"B05precision:tech_gwas":{}},ch)
        self.assertEqual(result[0]["code"],"B05")
