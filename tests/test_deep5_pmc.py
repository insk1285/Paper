import json, tempfile, unittest
from pathlib import Path
from unittest import mock
import deep5, deep5_pmc

JATS = b"""<article><body><sec><title>Introduction</title><p>Background text.</p></sec>
<sec><title>Discussion</title><p>We found X.</p><sec><title>Limitations</title><p>Further prospective studies are needed to confirm this association.</p></sec></sec></body></article>"""


class PMCTests(unittest.TestCase):
    def test_sections(self):
        secs = deep5_pmc.jats_sections(JATS)
        self.assertEqual([t for t, _ in secs], ["Discussion"])
        self.assertIn("Further prospective", secs[0][1])

    def test_strict_fulltext_gaps(self):
        xml = b"""<article><body><sec><title>Discussion</title><p>Previous reports suggest that more research is needed on salt.</p>
<p>Further studies are needed to clarify pulmonary hypertension outcomes.</p>
<p>Future studies are needed to confirm whether our findings apply to older adults.</p>
<p>The function of CBX5 in PH remains unclear and warrants further studies.</p></sec></body></article>"""
        g = deep5_pmc.fulltext_gaps({"pmid": "1", "sections": []}, "2022", "HTN", xml)
        self.assertEqual(len(g), 1)
        self.assertIn("our findings", g[0]["sentence"])

    def test_pipeline_offline(self):
        with tempfile.TemporaryDirectory() as d:
            deep5.DATA, deep5.OUT = Path(d) / "data", Path(d) / "out"
            deep5.DATA.mkdir()
            rec = {"pmid": "1", "year": "2022", "journal": "J", "title": "Hypertension cohort", "abstract": [{"label": "", "text": "We studied a cohort."}],
                   "publication_types": [], "mesh": [{"d": "Hypertension", "major": True, "q": ["therapy"]}], "keywords": []}
            (deep5.DATA / "HTN_abstracts.jsonl").write_text(json.dumps(rec) + "\n", encoding="utf-8")
            def fake_get(url, params=None, as_json=True):
                if as_json: return {"resultList": {"result": [{"pmid": "1", "pmcid": "PMC9", "citedByCount": "8", "isOpenAccess": "Y", "inEPMC": "Y"}]}}
                return JATS
            with mock.patch.object(deep5_pmc, "get", fake_get), mock.patch.object(deep5_pmc, "aws_fulltext", lambda p: None):
                deep5_pmc.meta("HTN"); deep5_pmc.meta("HTN")  # second run resumes, queries nothing
                deep5_pmc.fulltext("HTN")
                res = deep5_pmc.analyze("HTN")
            self.assertEqual(len(list(deep5.read_records(deep5.DATA / "pmc" / "HTN_meta.jsonl"))), 1)
            self.assertEqual((res["open_access"], res["with_fulltext_sections"]), (1, 1))
            self.assertEqual(res["abstract_vs_fulltext"]["gap_in_abstract"], 0)
            self.assertEqual(res["abstract_vs_fulltext"]["gap_in_fulltext"], 1)
            self.assertEqual(res["best_available"], {"papers": 1, "with_gap": 1, "share": 1.0})

    def test_aws_fulltext_latest_version(self):
        listing = (b'<ListBucketResult xmlns="http://s3.amazonaws.com/doc/2006-03-01/">'
                   b"<CommonPrefixes><Prefix>PMC9.1/</Prefix></CommonPrefixes>"
                   b"<CommonPrefixes><Prefix>PMC9.2/</Prefix></CommonPrefixes></ListBucketResult>")
        seen = []
        def fake_s3(url):
            seen.append(url)
            return listing if "list-type" in url else JATS
        with mock.patch.object(deep5_pmc, "s3_get", fake_s3):
            self.assertEqual(deep5_pmc.aws_fulltext("PMC9"), JATS)
        self.assertTrue(seen[-1].endswith("/PMC9.2/PMC9.2.xml"))
        with mock.patch.object(deep5_pmc, "s3_get", lambda url: None):
            self.assertIsNone(deep5_pmc.aws_fulltext("PMC9"))
        self.assertIsNone(deep5_pmc.aws_fulltext("not-a-pmcid"))

    def test_fetch_fulltext_falls_back_to_europepmc(self):
        with mock.patch.object(deep5_pmc, "aws_fulltext", lambda p: JATS):
            self.assertEqual(deep5_pmc.fetch_fulltext("PMC9"), (JATS, "pmc_aws"))
        with mock.patch.object(deep5_pmc, "aws_fulltext", lambda p: None), \
             mock.patch.object(deep5_pmc, "get", lambda url, params=None, as_json=True: JATS if url.endswith("PMC9/fullTextXML") else None):
            self.assertEqual(deep5_pmc.fetch_fulltext("PMC9"), (JATS, "europepmc"))


if __name__ == "__main__":
    unittest.main()
