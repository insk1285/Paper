import tempfile, unittest
from pathlib import Path
from icd_collection_batch import run_chain, STAGES, read, MAX_ROUNDS, START_DEADLINE_SECONDS
from icd_paper_corpus import write

class BatchChain(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.out=Path(self.temp.name)
        (self.out/"expansion").mkdir()
        write(self.out/"summary.json",{"planned":882,"remaining":648,"stop":"batch_limit"})
        write(self.out/"expansion/expansion_summary.json",{"new_queries_returned":0,"stop":"initial_882_incomplete"})
        write(self.out/"paper_summary.json",{"paper_records_enriched":0,"stop":"batch_limit","unique_pmid_index":1901})
        self.calls=[]
    def runner(self,stage,plan,out,scheduled,dry):
        self.calls.append((stage,scheduled,dry))
        if stage==STAGES[0]:
            x=read(out,"summary.json");x["remaining"]-=100;write(out/"summary.json",x)
        elif stage==STAGES[2]:
            x=read(out,"paper_summary.json");x["paper_records_enriched"]+=20;write(out/"paper_summary.json",x)
        return 0
    def run_batch(self,**kw):
        return run_chain(self.out,self.out,runner=kw.pop("runner",self.runner),window=kw.pop("window",lambda:True),**kw)
    def test_manual_then_guarded_serial_rounds(self):
        self.assertEqual(self.run_batch(),0)
        self.assertEqual([x[0] for x in self.calls],list(STAGES)*MAX_ROUNDS)
        self.assertEqual([x[1] for x in self.calls],[False]*len(STAGES)+[True]*len(STAGES)*(MAX_ROUNDS-1))
        self.assertEqual(read(self.out,"batch_chain_summary.json")["rounds_completed"],MAX_ROUNDS)
        self.assertEqual(read(self.out,"summary.json")["remaining"],648-100*MAX_ROUNDS)
    def test_scheduled_hold_no_requests(self):
        write(self.out/"paper_checkpoint.json",{"stop":"in_flight"})
        self.assertEqual(self.run_batch(scheduled=True),2)
        self.assertEqual(self.calls,[])
    def test_closed_window_no_requests(self):
        self.assertEqual(self.run_batch(scheduled=True,window=lambda:False),0)
        self.assertEqual(self.calls,[])
    def test_failure_stops_before_next_stage(self):
        def fail(stage,plan,out,scheduled,dry):
            self.calls.append(stage)
            return 2
        self.assertEqual(self.run_batch(runner=fail),2)
        self.assertEqual(self.calls,[STAGES[0]])
        self.calls=[]
        self.assertEqual(self.run_batch(scheduled=True),2)
        self.assertEqual(self.calls,[])
    def test_dry_run_exactly_one_round(self):
        self.assertEqual(self.run_batch(dry=True),0)
        self.assertEqual(len(self.calls),3)
    def test_source_reconciliation_hold_even_exit_zero(self):
        def fail(stage,plan,out,scheduled,dry):
            self.calls.append(stage)
            if stage==STAGES[0]:
                write(out/"summary.json",{"planned":882,"remaining":648,"stop":"source_reconciliation_required"})
            return 0
        self.assertEqual(self.run_batch(runner=fail),2)
        self.assertEqual(self.calls,[STAGES[0]])
    def test_no_progress_does_not_loop(self):
        def idle(stage,plan,out,scheduled,dry):
            self.calls.append(stage);return 0
        self.assertEqual(self.run_batch(runner=idle),0)
        self.assertEqual(len(self.calls),3)
        self.assertEqual(read(self.out,"batch_chain_summary.json")["stop"],"no_progress_review")
    def test_time_budget_stops_next_round(self):
        ticks=iter([0,START_DEADLINE_SECONDS])
        self.assertEqual(self.run_batch(clock=lambda:next(ticks)),0)
        self.assertEqual(len(self.calls),3)
        self.assertEqual(read(self.out,"batch_chain_summary.json")["stop"],"batch_time_limit")

    def test_partial_expansion_source_stop_rebuilds_offline_without_releasing_hold(self):
        write(self.out/"paper_checkpoint.json",{"stop":"batch_limit","records":{}})
        calls=[]
        def fail(stage,plan,out,scheduled,dry):
            calls.append(stage)
            if stage==STAGES[1]:
                write(out/"expansion/expansion_summary.json",{"new_queries_returned":1,"stop":"source_stop"})
                return 2
            return 0
        def offline(plan,out):
            calls.append("offline_rebuild")
            return 0
        self.assertEqual(self.run_batch(runner=fail,rebuild=offline),2)
        self.assertEqual(calls,[STAGES[0],STAGES[1],"offline_rebuild"])
        s=read(self.out,"batch_chain_summary.json")
        self.assertEqual(s["stop"],"stage_failure")
        self.assertEqual(s["offline_rebuild_returncode"],0)
        self.assertEqual(read(self.out,"expansion/expansion_summary.json")["stop"],"source_stop")
        calls.clear()
        self.assertEqual(self.run_batch(scheduled=True,runner=fail,rebuild=offline),2)
        self.assertEqual(calls,[])

    def test_manual_paper_recovery_precedes_any_new_search(self):
        write(self.out/"paper_checkpoint.json",{"stop":"source_stop"})
        write(self.out/"paper_summary.json",{"stop":"source_stop","paper_records_enriched":10})
        def fail(stage,plan,out,scheduled,dry):
            self.calls.append(stage);return 2
        self.assertEqual(self.run_batch(runner=fail),2)
        self.assertEqual(self.calls,[STAGES[2]])

    def test_successful_paper_recovery_consumes_one_round(self):
        write(self.out/"paper_checkpoint.json",{"stop":"source_stop"})
        write(self.out/"paper_summary.json",{"stop":"source_stop","paper_records_enriched":10})
        def recover(stage,plan,out,scheduled,dry):
            if stage==STAGES[2]:
                write(out/"paper_checkpoint.json",{"stop":"batch_limit"})
                s=read(out,"paper_summary.json");s["stop"]="batch_limit";write(out/"paper_summary.json",s)
            return self.runner(stage,plan,out,scheduled,dry)
        self.assertEqual(self.run_batch(runner=recover),0)
        self.assertEqual([c[0] for c in self.calls],[STAGES[2]]+list(STAGES)*(MAX_ROUNDS-1))
        self.assertFalse(self.calls[0][1])
        self.assertTrue(all(c[1] for c in self.calls[1:]))
        self.assertTrue(read(self.out,"batch_chain_summary.json")["rounds"][0]["reviewed_paper_recovery_only"])

    def test_multiple_source_holds_stop_without_requests(self):
        write(self.out/"paper_checkpoint.json",{"stop":"source_stop"})
        write(self.out/"expansion/checkpoint.json",{"stop":"source_stop"})
        self.assertEqual(self.run_batch(),2)
        self.assertEqual(self.calls,[])
        self.assertTrue(read(self.out,"batch_chain_summary.json")["multiple_source_holds"])
