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
