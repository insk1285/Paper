import unittest
from icd_deep_digest import eligible_pair
class DeepDigestTest(unittest.TestCase):
    def test_shared_pmids_are_excluded(self):
        self.assertIsNone(eligible_pair({"1","2"},{"1","3"}))
        self.assertEqual(eligible_pair({"1","2","3"},{"1","4","5"}),({"2","3"},{"4","5"}))
    def test_no_single_paper_pair(self):
        self.assertIsNone(eligible_pair({"1"},{"2","3"}))

    def test_build_excludes_adjacent_and_shared_samples(self):
        import json,tempfile
        from pathlib import Path
        from icd_deep_digest import build
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)
            def w(n,obj):(d/n).write_text(json.dumps(obj),encoding="utf-8")
            def paper(p,cs):
                return {"pmid":str(p),"title":"study","status":"abstract_cues_digested","codes":cs,"scope_status_by_code":{c:"literal_title_anchor_review" for c in cs},"mechanism_cues":["inflammation"],"method_cues":["single_cell"]}
            rs=[paper(1,["A00"]),paper(2,["A00"]),paper(3,["B00"]),paper(4,["B00"]),paper(5,["A00","B00"]),paper(6,["B00"])]
            (d/"paper_digests.jsonl").write_text("\n".join(json.dumps(x) for x in rs)+"\n",encoding="utf-8")
            w("summary.json",{"source_run":1,"unique_pmids":6,"categories_total":2,"candidate_digests":1})
            w("category_digests.json",[{"code":c,"label":c,"chapter":"I","track":"disease_mechanism_clinical"} for c in ["A00","B00"]])
            w("candidate_digests.json",[{"code":"A00","label":"A","research_type":"single_cell","same_chapter_status":"supported","leave_one_out_supported":True,"donor_method_review_references":[{"donor_code":"B00","reference":{"pmid":str(p)}} for p in [3,4,5,6]],"target_exact_anchored_abstract_references":[],"target_exact_unresolved_references":[],"target_dataset_references":[],"remaining_gates":[]}])
            w("reviews.json",{"studies":[{"pmid":"6","adjacent_not_equivalent_codes":["B00"]}]})
            s,profiles,pairs,leads,briefs,queue,reviewed,adjacent,strata=build(d,d/"reviews.json")
            self.assertEqual(s["cross_disease_cue_pair_rows"],1)
            self.assertEqual(s["candidate_transfer_review_leads"],1)
            self.assertEqual(leads[0]["target_context_pmids"],["1","2"])
            self.assertEqual(leads[0]["donor_exact_query_pmids"],["3","4"])
            self.assertEqual(s["adjacent_phenotype_exclusions"],1)
            self.assertEqual(s["validated_shared_mechanisms"],0)

    def test_distinct_scope_exclusion_reasons(self):
        from icd_deep_digest import excluded_scope
        r={"adjacent_not_equivalent_codes":["A"],"nonprimary_context_codes":["B"],"protocol_only_codes":["C"]}
        self.assertEqual(excluded_scope(r,"A"),"adjacent_phenotype_not_equivalent")
        self.assertEqual(excluded_scope(r,"B"),"nonprimary_disease_context")
        self.assertEqual(excluded_scope(r,"C"),"protocol_without_reported_outcome")
        self.assertIsNone(excluded_scope(r,"D"))

    def test_source_review_strata_and_dataset_reuse(self):
        import json,tempfile
        from pathlib import Path
        from icd_deep_digest import build
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)
            def w(n,obj):(d/n).write_text(json.dumps(obj),encoding="utf-8")
            w("summary.json",{"source_run":1,"unique_pmids":2,"categories_total":1,"candidate_digests":0})
            w("category_digests.json",[{"code":"M41","label":"Scoliosis","chapter":"XIII","track":"disease_mechanism_clinical"}])
            w("candidate_digests.json",[])
            rows=[{"pmid":str(i),"title":"test","status":"abstract_cues_digested","codes":["M41"],"scope_status_by_code":{"M41":"literal_title_anchor_review"},"mechanism_cues":[],"method_cues":[]} for i in (1,2)]
            (d/"paper_digests.jsonl").write_text("\n".join(json.dumps(x) for x in rows)+"\n",encoding="utf-8")
            w("reviews.json",{"version":3,"studies":[{"pmid":str(i),"target_codes":["M41"],"evidence_strata":["human_AIS"],"dataset_candidates":[{"id":"GSE1","files_verified":False}]} for i in (1,2)]})
            s,*_,evidence=build(d,d/"reviews.json")
            self.assertEqual(s["reviewed_evidence_strata"],1)
            self.assertEqual(s["reviewed_dataset_accession_candidates"],1)
            self.assertEqual(evidence["strata"][0]["pmids"],["1","2"])
            self.assertTrue(evidence["dataset_references"][0]["reuse_review_required"])
            self.assertFalse(evidence["dataset_references"][0]["independence_verified"])
