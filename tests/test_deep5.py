import datetime as dt, unittest
from zoneinfo import ZoneInfo
from deep5 import cell_gaps, facets, in_window, methods_of, parse

XML = b"""<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>1</PMID><Article><Journal><JournalIssue><PubDate><Year>2022</Year></PubDate></JournalIssue><ISOAbbreviation>J</ISOAbbreviation></Journal>
<ArticleTitle>A Mendelian randomization study of hypertension</ArticleTitle><Abstract><AbstractText Label="CONCLUSIONS">Further studies are needed to clarify this.</AbstractText></Abstract>
<PublicationTypeList><PublicationType>Journal Article</PublicationType></PublicationTypeList></Article>
<MeshHeadingList><MeshHeading><DescriptorName MajorTopicYN="N">Hypertension</DescriptorName><QualifierName MajorTopicYN="Y">genetics</QualifierName></MeshHeading>
<MeshHeading><DescriptorName MajorTopicYN="Y">Obesity</DescriptorName></MeshHeading><MeshHeading><DescriptorName MajorTopicYN="N">Aged</DescriptorName></MeshHeading></MeshHeadingList>
<ChemicalList><Chemical><NameOfSubstance>Losartan</NameOfSubstance></Chemical></ChemicalList>
</MedlineCitation><PubmedData><ArticleIdList><ArticleId IdType="doi">10.1/x</ArticleId></ArticleIdList></PubmedData></PubmedArticle></PubmedArticleSet>"""


class Deep5Tests(unittest.TestCase):
    def test_parse_and_facets(self):
        r = parse(XML)[0]
        self.assertEqual((r["doi"], r["chemicals"], r["n_authors"]), ("10.1/x", ["Losartan"], 0))
        self.assertEqual(r["pmid"], "1"); self.assertEqual(r["year"], "2022")
        self.assertTrue(r["mesh"][0]["major"])
        q, x, p = facets(r, "HTN")
        self.assertEqual(q, {"genetics"}); self.assertEqual(x, {"Obesity"}); self.assertEqual(p, {"older"})
        self.assertIn("mendelian_randomization", methods_of(r))

    def test_cell_gaps(self):
        rows = [{"a"}] * 50 + [{"b"}] * 50
        cols = [{"x"}] * 50 + [{"y"}] * 50
        holes, rt, ct = cell_gaps(rows, cols, 100)
        self.assertEqual({(h["row"], h["method"]) for h in holes}, {("a", "y"), ("b", "x")})

    def test_compare_matrices(self):
        from deep5 import compare_matrices
        # epidemiology x animal_model is rare everywhere: not a hole; therapy x rct is thin only in B
        a = {"epidemiology": {"_n": 100, "cohort": 60}, "therapy": {"_n": 100, "rct": 40}}
        b = {"epidemiology": {"_n": 100, "cohort": 55}, "therapy": {"_n": 100, "rct": 1}}
        c = {"epidemiology": {"_n": 100, "cohort": 50, "animal_model": 1}, "therapy": {"_n": 100, "rct": 35}}
        h = compare_matrices({"A": a, "B": b, "C": c})
        self.assertEqual([(x["row"], x["method"]) for x in h["B"]], [("therapy", "rct")])
        self.assertEqual(h["A"], []); self.assertEqual(h["C"], [])

    def test_window(self):
        ny = ZoneInfo("America/New_York")
        self.assertTrue(in_window(dt.datetime(2026, 12, 15, 22, tzinfo=ny)))
        self.assertFalse(in_window(dt.datetime(2026, 12, 15, 12, tzinfo=ny)))

    def test_plausible_pairs(self):
        from deep5 import plausible
        self.assertFalse(plausible("Knee Prosthesis", "animal_model"))
        self.assertFalse(plausible("Arthroplasty, Replacement, Hip", "in_vitro"))
        self.assertFalse(plausible("nursing", "animal_model"))
        self.assertFalse(plausible("Diabetes Mellitus, Experimental", "rct"))
        self.assertFalse(plausible("veterinary", "microbiome"))
        self.assertFalse(plausible("Machine Learning", "single_cell"))
        self.assertTrue(plausible("Coronary Artery Disease", "mendelian_randomization"))
        self.assertTrue(plausible("nursing", "digital_health"))
        rows = [{"Knee Prosthesis"}] * 50 + [{"Kidney"}] * 50
        cols = [set()] * 50 + [{"animal_model"}] * 50
        holes, _, _ = cell_gaps(rows, cols, 100, min_expected=1)
        self.assertNotIn(("Knee Prosthesis", "animal_model"), {(h["row"], h["method"]) for h in holes})

    def test_text_quals_and_near_heading(self):
        from deep5 import text_quals
        r = {"title": "Prevalence and drug treatment of depression", "abstract": [{"label": "", "text": "Mortality was higher."}]}
        self.assertEqual(text_quals(r) >= {"epidemiology", "drug therapy", "therapy", "mortality"}, True)
        rec = {"mesh": [{"d": "Depression", "major": True, "q": ["drug therapy"]}, {"d": "Aged", "major": False, "q": []}]}
        q, x, p = facets(rec, "DEP")
        self.assertEqual((q, x, p), ({"drug therapy"}, set(), {"older"}))
        rec["mesh"].append({"d": "Depressive Disorder", "major": True, "q": ["genetics"]})
        self.assertEqual(facets(rec, "DEP")[0], {"genetics"})


if __name__ == "__main__":
    unittest.main()


class Deep5PipelineTests(unittest.TestCase):
    def test_collect_and_analyze_offline(self):
        import json, tempfile, deep5
        from pathlib import Path
        from unittest import mock
        with tempfile.TemporaryDirectory() as d:
            deep5.DATA, deep5.OUT = Path(d) / "data", Path(d) / "out"
            def fake(endpoint, data):
                if endpoint.startswith("esearch"):
                    return json.dumps({"esearchresult": {"count": "1", "idlist": ["1"]}}).encode()
                return XML
            with mock.patch.object(deep5, "call", fake), mock.patch.object(deep5, "YEARS", range(2022, 2023)):
                self.assertEqual(deep5.collect("HTN", now=True), 1)
                # an interrupted run leaves a half line; a rerun must still work
                with open(deep5.DATA / "HTN_abstracts.jsonl", "a", encoding="utf-8") as f: f.write('{"pmid": "2", "ti')
                self.assertEqual(deep5.collect("HTN", now=True), 1)
                res = deep5.analyze("HTN")
            self.assertEqual(res["papers"], 1)
            self.assertEqual(res["papers_with_remaining_gap"], 1)
            self.assertTrue((deep5.OUT / "HTN" / "summary.json").exists())
            self.assertEqual(len(list((deep5.DATA / "raw" / "HTN").glob("*.xml.gz"))), 1)
