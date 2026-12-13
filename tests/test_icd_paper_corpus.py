import unittest
from icd_checkpoint_collect import sample_ids
from icd_paper_corpus import archive_index, add_checkpoint, annotate, corpus_digest
class CorpusTests(unittest.TestCase):
    def test_id_sampling(self):
        self.assertEqual(sample_ids({"idlist":["123","456"]},20),["123","456"])
        for ids in (["abc"],["123","123"],["0"],None):
            with self.assertRaises(ValueError):sample_ids({"idlist":ids},20)
    def test_archive_and_checkpoint_links(self):
        r={"pmid":"1","title":"Asthma","doi":"10.1/a","method_term_cues":{"gwas":True}}
        idx=archive_index([{"code":"J45","question":"gwas_eas","papers":[{"records":[r]}]}])
        add_checkpoint(idx,{1:{"status":"ok","sample_pmids":["1","2"],"count":10,"code":"A00","metric":"total","kind":"baseline","query":"x","sample_complete":False}})
        self.assertEqual(len(idx),2)
        self.assertEqual(len(idx["1"]["links"]),2)
        self.assertEqual(corpus_digest(idx,"h"),corpus_digest(dict(reversed(list(idx.items()))),"h"))
    def test_abstract_cues_are_not_claims(self):
        r=annotate({"pmid":"1","doi":"","title":"Asthma","abstract_sections":[{"text":"Oxidative stress and apoptosis."}],"publication_types":[],"mesh":[]})
        self.assertEqual(set(r["abstract_mechanism_cues"]),{"oxidative_stress","cell_death"})
        self.assertFalse(r["mechanism_validated"])
        self.assertNotIn("abstract_sections",r)

    def test_monotonic_checkpoint_growth(self):
        import tempfile
        from pathlib import Path
        from icd_paper_corpus import load_state,write
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"state.json"
            s=load_state(p,"stable",{"1":{}})
            s["records"]={"1":{"pmid":"1"}};s["stop"]="complete";write(p,s)
            g=load_state(p,"stable",{"1":{},"2":{}})
            self.assertEqual(g["known_ids"],["1","2"])
            self.assertEqual(g["stop"],"batch_limit")
            self.assertEqual(g["records"],s["records"])
            write(p,g)
            with self.assertRaises(ValueError):load_state(p,"stable",{"1":{}})
            with self.assertRaises(ValueError):load_state(p,"wrong",{"1":{},"2":{}})
    def test_legacy_checkpoint_migration_holds(self):
        import tempfile
        from pathlib import Path
        from icd_paper_corpus import load_state,write
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"state.json"
            write(p,{"plan_sha256":"old","stop":"source_stop","records":{"1":{"pmid":"1"}}})
            g=load_state(p,"new",{"1":{},"2":{}},"old")
            self.assertEqual(g["version"],2)
            self.assertEqual(g["stop"],"source_stop")
            with self.assertRaises(ValueError):load_state(p,"new",{"1":{}},"other")
    def test_limitation_cues_are_not_inferences(self):
        r=annotate({"pmid":"1","doi":"","title":"Test","abstract_sections":[{"text":"Further studies are needed given the small sample size."}],"publication_types":[],"mesh":[]})
        self.assertEqual(set(r["limitation_term_cues"]),{"future_research","small_sample"})
        self.assertFalse(r["novelty_validated"])

    def test_coverage_excludes_unsampled_categories(self):
        from icd_paper_corpus import coverage_profiles
        m={"rows":[{"code":c,"label":c,"chapter":"I"} for c in ["A00","A01","A02"]]}
        index={"1":{"links":[{"code":"A00"},{"code":"A01"},{"code":"A00"}]},
               "2":{"links":[{"code":"A00"}]}}
        rows,linked=coverage_profiles(m,index,{"1":{"abstract_available":True,"limitation_term_cues":["small_sample"]}})
        self.assertEqual(linked,2)
        self.assertEqual([r["sampled_pmids"] for r in rows],[2,1,0])
        self.assertEqual(rows[2]["status"],"not_sampled")
        self.assertEqual(rows[0]["enriched_pmids"],1)
        self.assertEqual(rows[1]["limitation_cue_pmids"],1)

    def test_decode_partial_and_identity_errors(self):
        from icd_paper_corpus import decode_batch,BatchIdentityError
        def article(p):
            return f"<PubmedArticle><MedlineCitation><PMID>{p}</PMID><Article><ArticleTitle>Study</ArticleTitle><Abstract><AbstractText>Immune response.</AbstractText></Abstract></Article></MedlineCitation></PubmedArticle>"
        def wrap(*items):return ("<PubmedArticleSet>"+"".join(items)+"</PubmedArticleSet>").encode()
        r=decode_batch(wrap(article("1")),["1","2"])
        self.assertEqual([x["pmid"] for x in r["records"]],["1"])
        self.assertEqual(r["missing_pmids"],["2"])
        book="<PubmedBookArticle><BookDocument><PMID>2</PMID><Book><BookTitle>Book</BookTitle></Book></BookDocument></PubmedBookArticle>"
        r=decode_batch(wrap(article("1"),book),["1","2"])
        self.assertEqual(r["missing_pmids"],[])
        self.assertEqual(r["records"][1]["title"],"Book")
        for raw,reason in [(wrap(),"efetch_empty_batch"),(wrap(article("1"),article("1")),"efetch_duplicate_pmid"),(wrap(article("3")),"efetch_unrequested_pmid")]:
            with self.assertRaises(BatchIdentityError) as e:decode_batch(raw,["1","2"])
            self.assertEqual(e.exception.details["category"],reason)
        with self.assertRaises(ValueError):decode_batch(wrap("<ERROR>source error</ERROR>"),["1"])
    def test_partial_quarantine_and_no_automatic_refetch(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch
        from icd_paper_corpus import enrich,write
        with TemporaryDirectory() as d:
            path=Path(d)/"state.json"
            index={str(i):{"archived_titles":[]} for i in range(1,5)}
            answer={"records":[{"pmid":str(i)} for i in range(1,4)],"missing_pmids":["4"],"response_sha256":"h","retrieved_at":"t"}
            with patch("icd_paper_corpus.in_window",return_value=True),patch("icd_paper_corpus.request",return_value=answer) as request:
                state,attempts=enrich(index,"h",path,False)
                self.assertEqual(attempts,1);self.assertEqual(state["stop"],"complete_or_review_hold")
                self.assertEqual(set(state["records"]),{"1","2","3"})
                self.assertEqual(set(state["unresolved_pmids"]),{"4"})
                state,attempts=enrich(index,"h",path,True)
                self.assertEqual(attempts,0);self.assertEqual(request.call_count,1)
    def test_reviewed_legacy_batch_priority(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch
        from icd_paper_corpus import enrich,write
        with TemporaryDirectory() as d:
            path=Path(d)/"state.json"
            old=[str(i) for i in range(100,125)]
            index={x:{"archived_titles":[]} for x in old+["1"]}
            write(path,{"version":2,"known_ids":old,"plan_sha256":"h","stop":"source_stop","source_error":"incomplete or duplicate efetch","records":{}})
            with patch("icd_paper_corpus.in_window",return_value=True),patch("icd_paper_corpus.request",side_effect=ValueError("source failure")) as request:
                state,n=enrich(index,"h",path,True)
                self.assertEqual(n,0)
                state,n=enrich(index,"h",path,False)
                self.assertEqual(n,1);self.assertEqual(request.call_args.args[0],old[:20])
                self.assertEqual(state["in_flight_pmids"],old[:20])
                self.assertEqual(state["stop"],"source_stop")

    def test_exact_priority_and_general_reserve(self):
        from icd_paper_priority import groups_from_gaps,choose_pending,progress
        def entry(code,q):
            return {"archived_titles":[],"links":[{"code":code,"query_sha256":q}]}
        index={str(i):entry("A00","gwas") if i<=8 else entry("B00","mr") if i<=16 else entry("C00","total") for i in range(1,31)}
        def gap(code,tech,q):
            return {"code":code,"technology":tech,"metric_source":{"query_sha256":q},"ratio":.2,
               "leave_one_out_all_supported":True,"same_chapter":{"status":"insufficient_peers"}}
        gaps={"candidate_gaps":[gap("A00","gwas","gwas"),gap("B00","mr","mr")]}
        groups=groups_from_gaps(index,gaps,gaps)
        self.assertEqual(len(groups),2)
        chosen,s=choose_pending(index,{"1":{}},{"9":{}},groups,limit=10)
        self.assertEqual(len(chosen),10);self.assertEqual(len(set(chosen)),10)
        self.assertEqual(chosen[:4],["2","10","3","11"])
        self.assertEqual(s["selected_exact_candidate_pmids"],5)
        self.assertEqual(s["selected_general_pmids"],5)
        self.assertNotIn("1",chosen);self.assertNotIn("9",chosen)
        p=progress(groups,{"1":{"abstract_available":True}},{"9":{}})
        self.assertEqual(p["exact_candidate_pmids"],16)
        self.assertEqual(p["exact_candidate_pending"],14)
    def test_priority_respects_reviewed_first_batch(self):
        from icd_paper_priority import choose_pending
        index={str(i):{"archived_titles":[],"links":[]} for i in range(1,31)}
        groups=[{"pmids":["1","2","3","4"]}]
        chosen,_=choose_pending(index,{},{"21":{}},groups,limit=10,first=["20","21","22"])
        self.assertEqual(chosen[:2],["20","22"])
        self.assertNotIn("21",chosen)
    def test_priority_never_uses_broad_query_as_exact(self):
        from icd_paper_priority import groups_from_gaps
        index={"1":{"links":[{"code":"A00","query_sha256":"target"}]},
               "2":{"links":[{"code":"A00","query_sha256":"total"}]},
               "3":{"links":[{"code":"A01","query_sha256":"target"}]}}
        g={"code":"A00","technology":"mr","metric_source":{"query_sha256":"target"},"ratio":.1,
           "leave_one_out_all_supported":True,"same_chapter":{"status":"insufficient_peers"}}
        self.assertEqual(groups_from_gaps(index,{"candidate_gaps":[g]})[0]["pmids"],["1"])

    def test_new_ingestion_extracts_structured_metadata(self):
        r=annotate({"pmid":"1","doi":"","title":"Study","abstract_sections":[{"label":"METHODS","text":"A cohort study of 45 patients."}],"publication_types":[],"mesh":[]})
        self.assertEqual(r["research_structure"]["status"],"section_cues_extracted")
        self.assertEqual(r["research_structure"]["sample_size_mentions"][0]["count"],45)
        self.assertNotIn("abstract_sections",r)

    def test_expanded_serial_enrichment_capacity(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch
        from icd_paper_corpus import enrich,MAX_IDS,BATCH
        def answer(ids):
            return {"records":[{"pmid":p} for p in ids],"missing_pmids":[]}
        self.assertEqual(MAX_IDS,1200)
        self.assertEqual(BATCH,20)
        with TemporaryDirectory() as d:
            path=Path(d)/"state.json"
            index={str(i):{"archived_titles":[]} for i in range(1,MAX_IDS+2)}
            with patch("icd_paper_corpus.in_window",return_value=True),patch("icd_paper_corpus.request",side_effect=answer) as request:
                state,n=enrich(index,"h",path,False)
                self.assertEqual(n,MAX_IDS//BATCH)
                self.assertEqual(len(state["records"]),MAX_IDS)
                self.assertEqual(state["paper_batch_stop_reason"],"id_budget")
                self.assertTrue(all(len(c.args[0])==BATCH for c in request.call_args_list))
                state,n=enrich(index,"h",path,True)
                self.assertEqual(n,1)
                self.assertEqual(len(state["records"]),MAX_IDS+1)
                self.assertEqual(state["stop"],"complete")
                self.assertNotIn("paper_batch_stop_reason",state)
    def test_enrichment_elapsed_budget_resumes(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch
        from icd_paper_corpus import enrich,MAX_ENRICH_SECONDS
        def answer(ids):
            return {"records":[{"pmid":p} for p in ids],"missing_pmids":[]}
        with TemporaryDirectory() as d:
            path=Path(d)/"state.json"
            index={str(i):{"archived_titles":[]} for i in range(1,42)}
            with patch("icd_paper_corpus.in_window",return_value=True),patch("icd_paper_corpus.request",side_effect=answer),patch("icd_paper_corpus.time.monotonic",side_effect=[0,MAX_ENRICH_SECONDS]):
                state,n=enrich(index,"h",path,False)
                self.assertEqual(n,1)
                self.assertEqual(len(state["records"]),20)
                self.assertEqual(state["stop"],"batch_limit")
                self.assertEqual(state["paper_batch_stop_reason"],"elapsed_budget")
                self.assertNotIn("in_flight_pmids",state)
            with patch("icd_paper_corpus.in_window",return_value=True),patch("icd_paper_corpus.request",side_effect=answer):
                state,n=enrich(index,"h",path,True)
                self.assertEqual(n,2)
                self.assertEqual(len(state["records"]),41)
    def test_undercovered_codes_first_and_multi_code_deduplicated(self):
        from icd_paper_priority import choose_pending
        def e(*codes):
            return {"archived_titles":[],"links":[{"code":c} for c in codes]}
        index={"1":e("A"),"2":e("A"),"3":e("A"),"4":e("A","Z"),"5":e("Y")}
        chosen,stats=choose_pending(index,{"1":{},"2":{}},{},[],limit=2)
        self.assertEqual(set(chosen),{"4","5"})
        self.assertEqual(stats["selected_general_pmids"],2)
        self.assertEqual(index["4"]["links"],[{"code":"A"},{"code":"Z"}])


    def test_incremental_selection_mixes_three_work_types(self):
        from icd_abstract_backfill import choose_incremental
        idx={str(i):{"archived_titles":[],"links":[{"code":"A"}]} for i in range(1,61)}
        rec={str(i):{"pmid":str(i),"abstract_available":False} for i in range(1,11)}
        rec["11"]={"pmid":"11","abstract_available":True}
        pending,stats=choose_incremental(idx,rec,{"12":{}},{},[],limit=20,
            carryover=[str(i) for i in range(13,33)],prior_known_ids=[str(i) for i in range(1,51)])
        self.assertEqual(len(pending),20)
        self.assertEqual(len(set(pending)),20)
        self.assertGreaterEqual(stats["carried_selected_pmids"],10)
        self.assertGreaterEqual(stats["newly_indexed_selected_pmids"],4)
        self.assertEqual(stats["selected_backfill_pmids"],1)
        self.assertEqual(pending[0],"11")
        self.assertTrue(set(pending[:10])&set(str(i) for i in range(51,61)))
        self.assertFalse(set(pending)&set(str(i) for i in range(1,11)))
        self.assertNotIn("12",pending)
    def test_incremental_carryover_survives_elapsed_limit_and_new_arrivals(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch
        from icd_paper_corpus import enrich,MAX_ENRICH_SECONDS
        def answer(ids):
            return {"records":[{"pmid":p} for p in ids],"missing_pmids":[]}
        with TemporaryDirectory() as d:
            path=Path(d)/"state.json"
            index={str(i):{"archived_titles":[]} for i in range(1,61)}
            with patch("icd_paper_corpus.MAX_IDS",40),patch("icd_paper_corpus.in_window",return_value=True),patch("icd_paper_corpus.request",side_effect=answer),patch("icd_paper_corpus.time.monotonic",side_effect=[0,MAX_ENRICH_SECONDS]):
                s,_=enrich(index,"h",path,False)
            self.assertEqual(len(s["records"]),20)
            self.assertEqual(s["learning_carryover_pmids"],[str(i) for i in range(21,41)])
            self.assertEqual(s["last_learning_batch"]["older_pending_enriched"],20)
            index.update({str(i):{"archived_titles":[]} for i in range(61,81)})
            with patch("icd_paper_corpus.MAX_IDS",40),patch("icd_paper_corpus.in_window",return_value=True),patch("icd_paper_corpus.request",side_effect=answer) as fetch:
                s,_=enrich(index,"h",path,True)
                requested=[p for c in fetch.call_args_list for p in c.args[0]]
            self.assertEqual(len(requested),40)
            self.assertFalse(set(requested)&set(str(i) for i in range(1,21)))
            self.assertTrue(set(str(i) for i in range(21,41))<=set(requested))
            self.assertGreaterEqual(s["last_learning_batch"]["newly_indexed_enriched"],8)
            self.assertEqual(s["last_learning_batch"]["older_pending_enriched"]+s["last_learning_batch"]["newly_indexed_enriched"],40)
            self.assertEqual(s["learning_carryover_pmids"],[])
    def test_pending_learning_separates_holds_and_completed(self):
        from icd_abstract_backfill import pending_learning
        idx={str(i):{} for i in range(1,7)}
        rec={"1":{"abstract_available":False},"2":{"abstract_available":True},"3":{"abstract_available":True}}
        q=pending_learning(idx,rec,{"4":{}},{"3":{}},["1","2","4","5"])
        self.assertEqual(q["metadata_pending_pmids"],["5","6"])
        self.assertEqual(q["abstract_backfill_pending_pmids"],["2"])
        self.assertEqual(q["carryover_pmids"],["2","5"])
        self.assertEqual(q["summary"]["actionable_pending"],3)
        self.assertEqual(q["summary"]["metadata_with_no_abstract"],1)
        self.assertEqual(q["summary"]["structure_review_hold"],1)
        with self.assertRaises(ValueError):
            pending_learning(idx,rec,{},{},["999"])
    def test_reviewed_failed_batch_order_preserved_with_incremental_queue(self):
        from icd_abstract_backfill import choose_incremental
        idx={str(i):{"archived_titles":[]} for i in range(1,61)}
        rec={"1":{"abstract_available":True}}
        first=[str(i) for i in range(20,40)]
        chosen,stats=choose_incremental(idx,rec,{},{},[],40,first=first,carryover=["1","40"],prior_known_ids=[str(i) for i in range(1,51)])
        self.assertEqual(chosen[:20],first)
        self.assertEqual(stats["recovery_first_pmids"],20)
        self.assertEqual(len(chosen),40)

    def test_offline_worker_output_matches_serial(self):
        from concurrent.futures import ProcessPoolExecutor
        from unittest.mock import patch
        import icd_paper_corpus as c
        raw=("<PubmedArticleSet>"+ "".join(f"<PubmedArticle><MedlineCitation><PMID>{i}</PMID><Article><ArticleTitle>Study</ArticleTitle><Abstract><AbstractText>Immune response and apoptosis.</AbstractText></Abstract></Article></MedlineCitation></PubmedArticle>" for i in range(1,9))+"</PubmedArticleSet>").encode()
        ids=[str(i) for i in range(1,9)]
        a=c.decode_batch(raw,ids)
        with ProcessPoolExecutor(max_workers=4) as pool:
            with patch.object(c,"_ANNOTATION_POOL",pool):
                b=c.decode_batch(raw,ids)
        self.assertEqual(a["response_sha256"],b["response_sha256"])
        self.assertEqual(a["missing_pmids"],b["missing_pmids"])
        self.assertEqual([{k:v for k,v in r.items() if k!="retrieved_at"} for r in a["records"]],
                         [{k:v for k,v in r.items() if k!="retrieved_at"} for r in b["records"]])
    def test_offline_worker_bounds(self):
        import os
        from unittest.mock import patch
        from icd_paper_corpus import annotation_workers
        for value in ["0","5","bad"]:
            with patch.dict(os.environ,{"ICD_OFFLINE_ANNOTATION_WORKERS":value}):
                with self.assertRaises(ValueError):annotation_workers()
        with patch.dict(os.environ,{"ICD_OFFLINE_ANNOTATION_WORKERS":"4"}):
            self.assertEqual(annotation_workers(),4)

    def test_http_400_diagnostic_does_not_retry_or_store_body(self):
        import io,hashlib
        from urllib.error import HTTPError
        from unittest.mock import patch
        from icd_paper_corpus import request,EFetchHTTPError,batch_sha256
        body=b"Bad Request: invalid id. Private server details."
        error=HTTPError("https://example.invalid",400,"Bad Request",{"Retry-After":"60"},io.BytesIO(body))
        with patch("icd_paper_corpus.in_window",return_value=True),patch("icd_paper_corpus.time.sleep"),patch("icd_paper_corpus.urllib.request.urlopen",side_effect=error) as fetch:
            with self.assertRaises(EFetchHTTPError) as ctx:request(["12","34"])
        self.assertEqual(fetch.call_count,1)
        d=ctx.exception.details
        self.assertEqual(d["http_status"],400)
        self.assertTrue(d["retry_after_present"])
        self.assertEqual(d["request_batch_sha256"],batch_sha256(["12","34"]))
        self.assertEqual(d["response_prefix_sha256"],hashlib.sha256(body).hexdigest())
        self.assertEqual(d["source_body_category"],"invalid_identifier_notice")
        self.assertNotIn("Private server",str(d))
    def test_exact_reviewed_short_batch_is_not_padded(self):
        from icd_paper_corpus import planned_batches,validate_request_ids
        self.assertEqual(list(planned_batches(["3","4","1","2"],["3","4"])),[["3","4"],["1","2"]])
        with self.assertRaises(ValueError):list(planned_batches(["1","2","3"],["3","4"]))
        for ids in ([],["0"],["1","1"],["not_id"],["１２"]):
            with self.assertRaises(ValueError):validate_request_ids(ids)
    def test_reviewed_http_400_remains_held_after_failed_exact_retry(self):
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from unittest.mock import patch
        from urllib.error import HTTPError
        import io
        from icd_paper_corpus import enrich,write,EFetchHTTPError
        with TemporaryDirectory() as d:
            p=Path(d)/"state.json";index={str(i):{"archived_titles":[]} for i in range(1,31)}
            prior={"version":2,"known_ids":list(index),"plan_sha256":"h","stop":"source_stop",
                   "source_error":"HTTP Error 400: Bad Request","in_flight_pmids":["21","23"],"records":{"1":{"pmid":"1"}}}
            write(p,prior)
            err=EFetchHTTPError(["21","23"],HTTPError("https://example.invalid",400,"Bad Request",{},io.BytesIO(b"bad request")))
            with patch("icd_paper_corpus.in_window",return_value=True),patch("icd_paper_corpus.request",side_effect=err) as fetch:
                state,n=enrich(index,"h",p,True)
                self.assertEqual(n,0);fetch.assert_not_called()
                state,n=enrich(index,"h",p,False)
                self.assertEqual(n,1);fetch.assert_called_once_with(["21","23"])
            self.assertEqual(state["stop"],"source_stop")
            self.assertEqual(state["in_flight_pmids"],["21","23"])
            self.assertEqual(state["source_diagnostic"]["http_status"],400)
            self.assertEqual(state["records"],prior["records"])
