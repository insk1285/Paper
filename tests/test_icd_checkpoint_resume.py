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
