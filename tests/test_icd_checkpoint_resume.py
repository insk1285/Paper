import datetime as dt
import unittest
from icd_checkpoint_collect import in_window, check_resume, scheduled_hold, digest

class ResumeSafety(unittest.TestCase):
    def test_winter_summer_and_window(self):
        for value,expected in [
            ("2026-12-11T02:37:00+00:00",True),
            ("2026-07-10T02:37:00+00:00",True),
            ("2026-12-10T10:46:00+00:00",False),
            ("2026-12-12T16:00:00+00:00",True),
            ("2026-12-11T10:00:00+00:00",False)]:
            self.assertEqual(in_window(dt.datetime.fromisoformat(value)),expected)

    def test_resume_empty_checkpoint_and_hold(self):
        tasks=[dict(kind="baseline",code="A00",metric="total",query="x")]
        h=digest(tasks)
        s=dict(plan_sha256=h,planned=1,remaining=1,clean=0,warnings=0,
               baseline_returned=0,precision_returned=0,stop="outside_ncbi_window")
        check_resume(s,tasks,h,{})
        self.assertFalse(scheduled_hold(s))
        self.assertTrue(scheduled_hold(s|{"stop":"source_stop"}))
        self.assertTrue(scheduled_hold(s|{"stop":"source_reconciliation_required"}))
        for bad in ({"plan_sha256":"bad"},{"remaining":0},{"stop":"complete"},
                    {"stop":"dry_run"},{"warnings":1}):
            with self.assertRaises(ValueError):
                check_resume(s|bad,tasks,h,{})

    def test_resume_returned_count(self):
        tasks=[dict(kind="precision",code="A00",metric="total",query="x")]
        h=digest(tasks)
        done={("precision","A00","total","x"):tasks[0]|{"status":"query_warning","count":3}}
        s=dict(plan_sha256=h,planned=1,remaining=0,clean=0,warnings=1,
               baseline_returned=0,precision_returned=1,stop="complete")
        check_resume(s,tasks,h,done)
        self.assertFalse(scheduled_hold(s))

    def test_verified_legacy_cutover(self):
        from icd_checkpoint_collect import cutover_ready
        run={"id":5,"head_sha":"a","status":"completed","conclusion":"failure","event":"schedule"}
        receipt={"workflow_id":10,"required_state":"disabled_manually","reconciled_live_runs":[run]}
        w={"id":10,"state":"disabled_manually"};h={"total_count":1,"workflow_runs":[run]}
        self.assertTrue(cutover_ready(receipt,w,h))
        self.assertFalse(cutover_ready(receipt,w|{"state":"active"},h))
        self.assertFalse(cutover_ready(receipt,w,h|{"total_count":2}))
        self.assertFalse(cutover_ready(receipt,w,h|{"workflow_runs":[run|{"id":6}]}))
        self.assertFalse(cutover_ready(receipt,w,h|{"workflow_runs":[run|{"status":"in_progress"}]}))
    def test_batch_limit_checkpoint(self):
        from icd_checkpoint_collect import check_resume,digest
        tasks=[dict(kind="baseline",code="A00",metric="total",query="x")]
        h=digest(tasks)
        check_resume(dict(plan_sha256=h,planned=1,remaining=1,clean=0,warnings=0,
             baseline_returned=0,precision_returned=0,stop="batch_limit"),tasks,h,{})

    def test_gate_unknown_event_and_changed_state(self):
        from icd_checkpoint_collect import cutover_diagnostic
        r={"id":5,"head_sha":"a","status":"completed","conclusion":"failure","event":"schedule"}
        receipt={"workflow_id":10,"required_state":"disabled_manually","reconciled_live_runs":[r]}
        w={"id":10,"state":"disabled_manually"}
        self.assertEqual(cutover_diagnostic(receipt,w,{"total_count":2,"workflow_runs":[r,r|{"id":6,"event":"repository_dispatch"}]})["reason"],"unreviewed_run_history")
        self.assertEqual(cutover_diagnostic(receipt,w|{"state":"active"},{"total_count":1,"workflow_runs":[r]})["reason"],"workflow_not_disabled")

    def test_authenticated_gate_fails_closed_on_http_error(self):
        from unittest.mock import patch
        from urllib.error import HTTPError
        from icd_checkpoint_collect import reconcile
        with patch.dict("os.environ",{"GH_TOKEN":"unit-test-token"}),patch("icd_checkpoint_collect.github_get",side_effect=HTTPError("https://api.github.com",403,"forbidden",{"X-RateLimit-Remaining":"0"},None)) as get:
            self.assertFalse(reconcile())
            self.assertEqual(get.call_count,1)
            self.assertEqual(get.call_args.args[1],"unit-test-token")

    def test_transient_esearch_retry_then_success(self):
        from unittest.mock import patch
        from icd_checkpoint_collect import fetch
        fail={"status":"source_stop","count":None,"http_status":500,"retry_after":None}
        ok={"status":"ok","count":1}
        with patch("icd_checkpoint_collect._fetch_once",side_effect=[fail,fail,ok]) as req,patch("icd_checkpoint_collect.in_window",return_value=True),patch("icd_checkpoint_collect.time.sleep") as delay:
            result=fetch("test")
        self.assertEqual(req.call_count,3)
        self.assertEqual([c.args[0] for c in delay.call_args_list],[10,30])
        self.assertEqual(result["transient_retries"],2)
        self.assertEqual(result["status"],"ok")

    def test_transient_esearch_retry_holds_on_rate_limit_or_retry_after(self):
        from unittest.mock import patch
        from icd_checkpoint_collect import fetch
        for result in [{"status":"source_stop","http_status":429,"retry_after":None},{"status":"source_stop","http_status":503,"retry_after":"60"},{"status":"source_stop","error":"invalid PMID sample"}]:
            with patch("icd_checkpoint_collect._fetch_once",return_value=result) as req,patch("icd_checkpoint_collect.in_window",return_value=True),patch("icd_checkpoint_collect.time.sleep") as delay:
                self.assertEqual(fetch("test"),result)
                self.assertEqual(req.call_count,1)
                delay.assert_not_called()

    def test_transient_esearch_retry_stops_when_window_closes(self):
        from unittest.mock import patch
        from icd_checkpoint_collect import fetch
        fail={"status":"source_stop","count":None,"http_status":500,"retry_after":None}
        with patch("icd_checkpoint_collect._fetch_once",return_value=fail) as req,patch("icd_checkpoint_collect.in_window",side_effect=[True,False]),patch("icd_checkpoint_collect.time.sleep"):
            self.assertEqual(fetch("test"),fail)
            self.assertEqual(req.call_count,1)

    def test_esearch_shape_diagnostics_never_invent_zero(self):
        from icd_checkpoint_collect import esearch_shape
        import json
        for payload,category,retryable in [
            ({"esearchresult":{"retmax":"10","idlist":[]}},"esearch_missing_count",True),
            ({"esearchresult":{"ERROR":"backend error"}},"esearch_missing_count",False),
            ({"esearchresult":{"idlist":[],"errorlist":{"error":"rate limit"}}},"esearch_missing_count",False),
            ({"error":"API rate limit exceeded"},"esearch_source_reported_error",False),
            ({"esearchresult":{"count":True}},"esearch_invalid_count",False),
            ({"esearchresult":{"count":-1}},"esearch_invalid_count",False),
            ({},"esearch_missing_result",False),
        ]:
            result=esearch_shape(payload,json.dumps(payload).encode())
            self.assertEqual(result["error_category"],category)
            self.assertIsNone(result["count"])
            self.assertEqual(result["status"],"source_stop")
            self.assertEqual(result.get("retryable_shape",False),retryable)
        self.assertIsNone(esearch_shape({"esearchresult":{"count":"0","idlist":[]}},b"x"))

    def test_missing_count_single_bounded_retry(self):
        from unittest.mock import patch
        from icd_checkpoint_collect import fetch
        fail={"status":"source_stop","count":None,"error_category":"esearch_missing_count","retryable_shape":True,"retry_after":None}
        with patch("icd_checkpoint_collect._fetch_once",return_value=fail) as req,patch("icd_checkpoint_collect.in_window",return_value=True),patch("icd_checkpoint_collect.time.sleep") as delay:
            result=fetch("test")
        self.assertEqual(req.call_count,2)
        delay.assert_called_once_with(30)
        self.assertEqual(result["status"],"source_stop")
        self.assertIsNone(result["count"])
        for invalid in [fail|{"retryable_shape":False},fail|{"retry_after":"120"}]:
            with patch("icd_checkpoint_collect._fetch_once",return_value=invalid) as req,patch("icd_checkpoint_collect.in_window",return_value=True),patch("icd_checkpoint_collect.time.sleep") as delay:
                self.assertEqual(fetch("test"),invalid)
                self.assertEqual(req.call_count,1)
                delay.assert_not_called()
