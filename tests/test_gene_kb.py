import unittest,tempfile,pathlib
from gene_kb.collect import choose,annotations,parse_links,seeds,snapshot,verify,merge
from gene_kb.interpret import direction,join
class TestKB(unittest.TestCase):
    def setUp(self):
        self.s={"symbol":"STAT1","taxid":9606}
        self.h={"symbol":"STAT1","taxid":9606,"entrezgene":"6772"}
    def test_match(self): self.assertEqual(choose(self.s,[self.h])[0],"resolved")
    def test_species(self): self.assertEqual(choose(self.s,[dict(self.h,taxid=10090)])[0],"unresolved")
    def test_alias(self): self.assertEqual(choose(self.s,[dict(self.h,symbol="STAT2")])[0],"unresolved")
    def test_ambiguous(self): self.assertEqual(choose(self.s,[self.h,dict(self.h,entrezgene="2")])[0],"ambiguous")
    def test_duplicate(self): self.assertEqual(choose(self.s,[self.h,self.h])[0],"resolved")
    def test_qualifier(self):
        g,p=annotations({"go":{"BP":{"id":"GO:1","pubmed":[123,123,"bad"],"qualifier":"NOT","evidence":"IMP"}},"pathway":{"reactome":{"id":"R-HSA-1"}}})
        self.assertEqual((g[0]["pmids"],g[0]["qualifier"],p[0]["id"]),(["123"],"NOT","R-HSA-1"))
    def test_elink(self):
        self.assertEqual(parse_links({"linksets":[{"ids":["1"],"linksetdbs":[{"linkname":"gene_pubmed","links":["2","2"]}]},{"ids":["4"]}]},["1","4"]),{"1":["2"],"4":[]})
    def test_elink_bad(self):
        for data in ({},{"linksets":[{"ids":["1","2"]}]}):
            with self.assertRaises(ValueError): parse_links(data,["1","2"])
    def test_direction(self):
        self.assertEqual([direction(2,.01),direction(-2,.01),direction(2,.06),direction(.5,.01),direction(2,float("nan")),direction(2,-.1)],["up","down","not_DE","not_DE","not_evaluable","not_evaluable"])
    def test_join(self):
        rows=[{"symbol":"STAT1","log2FoldChange":"2","padj":"0.01"}]
        g=[{"taxid":9606,"status":"resolved","official_symbol":"STAT1","gene_id":"6772"}]
        e=[{"taxid":9606,"gene_id":"6772","pmid":"123","metadata_selected":True}]
        self.assertEqual(next(join(rows,g,e,9606))["candidate_pmids"],"123")
        self.assertEqual(next(join(rows,g,e,10090))["match_status"],"unmatched")
    def test_seeds(self): self.assertEqual(len(seeds("gene_kb/seeds.tsv")),50)
    def test_manifest(self):
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)
            snapshot(p,[],[],[],{})
            self.assertEqual(verify(p)["schema_version"],"1.0.0")
            (p/"genes.jsonl").write_text("corrupt")
            with self.assertRaises(ValueError): verify(p)
    def test_merge(self):
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)
            snapshot(p/"a",[{"symbol":"A","taxid":9606,"status":"resolved"}],[],[],{})
            snapshot(p/"b",[{"symbol":"B","taxid":9606,"status":"unresolved"}],[],[],{})
            self.assertEqual(merge(p,p/"out",2)["input_genes"],2)
if __name__=="__main__": unittest.main()
