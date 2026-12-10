import unittest
from icd_staged_expansion import baseline_metric,code_gate,result_count,archive_count
class ExpansionTests(unittest.TestCase):
    def test_baseline_metric_alias(self):
        self.assertEqual(baseline_metric({"metrics":["question:recent_total","precision:2021_2025"]}),"2021_2025")
        self.assertIsNone(baseline_metric({"metrics":["precision:tech_gwas"]}))
    def test_gate_requires_consistency(self):
        x={"total":100,"2016_2020":20,"2021_2025":30,"2026_ytd":10}
        self.assertEqual(code_gate(x),"technical_baseline_pass")
        self.assertEqual(code_gate(x|{"2021_2025":None}),"baseline_missing_or_warning")
        self.assertEqual(code_gate(x|{"total":50}),"baseline_inconsistent")
        self.assertEqual(code_gate(x|{"2021_2025":0}),"baseline_recent_zero_review")
    def test_archive_reuse_not_warning(self):
        r={"archive_matches":[{"clean":True,"count":20}]}
        self.assertEqual(archive_count(r),20)
        self.assertIsNone(archive_count({"archive_matches":r["archive_matches"]+[{"clean":True,"count":21}]}))
        self.assertIsNone(archive_count({"archive_matches":[{"clean":False,"count":20}]}))
    def test_warning_not_clean(self):
        r={"code":"A00","query":"x","query_sha256":"h","reconciliation_status":"no_archived_match"}
        self.assertIsNone(result_count(r,{},{"h":{"status":"query_warning","count":0}}))
        self.assertEqual(result_count(r,{},{"h":{"status":"ok","count":12}}),12)
