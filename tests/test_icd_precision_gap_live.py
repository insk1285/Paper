import unittest
from icd_precision_gap_live import analyze,features,usable,TECH
def record(n,status="ok"):return {"count":n,"status":status}
def fixture(value):
    return {"total":record(1000),"2016_2020":record(200),"2021_2025":record(400),
            "2026_ytd":record(50),"tech_clinical_trial":record(20),
            **{"tech_"+t:record(value) for t in TECH}}
class LiveGapTests(unittest.TestCase):
    def test_warning_is_not_zero(self):
        self.assertIsNone(usable(record(0,"query_warning")))
        self.assertEqual(usable(record(0)),0)
    def test_denominator_consistency(self):
        data={"A":fixture(10)}
        self.assertIsNotNone(features(data,"A"))
        data["A"]["total"]=record(300)
        self.assertIsNone(features(data,"A"))
    def test_gap_excludes_target_technology_from_matching(self):
        data={c:fixture(2 if c=="A" else 40) for c in "ABCDE"}
        labels={c:{"label":c,"chapter":"I"} for c in data}
        r=analyze(data,labels)
        self.assertEqual(r["summary"]["technology_comparisons"],40)
        self.assertEqual(r["summary"]["candidate_gaps"],8)
        self.assertTrue(all(x["leave_one_out_all_supported"] and x["same_chapter"]["status"]=="candidate_gap" for x in r["candidate_gaps"]))
        data["A"]["tech_spatial"]=record(0,"query_warning")
        r=analyze(data,labels)
        self.assertEqual(r["summary"]["candidate_gaps"],7)
        self.assertEqual(r["summary"]["status_counts"]["hold_warning_or_denominator"],1)

    def test_same_chapter_independent_peer_selection(self):
        data={c:fixture(2 if c=="TARGET" else 40) for c in ["TARGET"]+[f"A{i:02}" for i in range(10)]+["Z1","Z2","Z3","Z4"]}
        labels={c:{"label":c,"chapter":"I" if c=="TARGET" or c.startswith("Z") else "II"} for c in data}
        result=analyze(data,labels)
        row=next(r for r in result["candidate_gaps"] if r["code"]=="TARGET" and r["technology"]=="gwas")
        self.assertEqual(row["peers"],[f"A{i:02}" for i in range(10)])
        self.assertEqual(row["same_chapter"]["peers"],["Z1","Z2","Z3","Z4"])
        self.assertEqual(row["same_chapter"]["status"],"candidate_gap")
        self.assertTrue(row["same_chapter_leave_one_out_all_supported"])
        data["Z4"]["tech_gwas"]=record(0,"query_warning")
        row=next(r for r in analyze(data,labels)["candidate_gaps"] if r["code"]=="TARGET" and r["technology"]=="gwas")
        self.assertEqual(row["same_chapter"]["peers"],["Z1","Z2","Z3"])
        self.assertFalse(row["same_chapter_leave_one_out_all_supported"])
