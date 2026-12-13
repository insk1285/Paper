import json,tempfile,unittest
from pathlib import Path
from icd_cross_disease_gap_review import mechanism_rows,scoped_pairs,paper_delta
class CrossDiseaseTests(unittest.TestCase):
    def test_mechanism_scope(self):
        drug={"mechanisms":[{"targetType":"single protein","targets":["A"],"actionType":"INHIBITOR"},
            {"targetType":"protein complex","targets":["A","B"],"actionType":"INHIBITOR"},
            {"targetType":"single protein","targets":["A"],"actionType":"BINDING AGENT"},
            {"targetType":"single protein","targets":["A"],"actionType":"AGONIST"}]}
        self.assertEqual([(t,a) for t,a,m in mechanism_rows(drug)],[("A","INHIBITOR"),("A","AGONIST")])
    def test_scoped_pairs(self):
        t={"candidate_codes":["J44","J45"],"direct_source_indication_pair_candidates":[{"drug_id":"D","disease_id":"E1"},{"drug_id":"D","disease_id":"E2"}],
            "new_ontology_context":[{"disease_ids":["E1"],"code_candidates":[{"code":"J44","disease_id":"E1"}]},
              {"disease_ids":["E2"],"code_candidates":[{"code":"J44","disease_id":"E2"},{"code":"J45","disease_id":"E2"}]}]}
        self.assertEqual(list(scoped_pairs(t)),[("D","E1","J44")])
    def test_delta(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); prev=root/"old";cur=root/"new";out=root/"out";out.mkdir()
            def snapshot(folder,run,items):
                (folder/"qualitative").mkdir(parents=True)
                (folder/"summary.json").write_text(json.dumps({"source_run":run,"unique_pmids":len(items)}))
                rows=[{"pmid":i,"source_evidence_sha256":h,"codes":["J44"],"status":"x","source":"url"} for i,h,q in items]
                qual=[{"pmid":i,"source_evidence_sha256":h,"review":q} for i,h,q in items]
                for p,rs in [(folder/"paper_digests.jsonl",rows),(folder/"qualitative/paper_assessments.jsonl",qual)]:
                    p.write_text("".join(json.dumps(r)+"\n" for r in rs),encoding="utf-8")
            snapshot(prev,1,[("1","a",0),("2","b",0),("3","c",0),("5","e",0)])
            snapshot(cur,2,[("1","a",0),("2","bb",0),("3","c",1),("4","d",0)])
            s=paper_delta(prev,cur,out)
            self.assertEqual(s["paper_delta"],{"unchanged_reuse":1,"paper_digest_or_scope_changed":1,"qualitative_appraisal_changed":1,"new_pmid":1,"missing_from_current_snapshot":1})
            self.assertEqual(len((out/"incremental_paper_review_queue.jsonl").read_text().splitlines()),4)
if __name__=="__main__":unittest.main()
