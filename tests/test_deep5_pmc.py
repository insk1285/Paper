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
            with mock.patch.object(deep5_pmc, "get", fake_get):
                deep5_pmc.meta("HTN"); deep5_pmc.meta("HTN")  # second run resumes, queries nothing
                deep5_pmc.fulltext("HTN")
                res = deep5_pmc.analyze("HTN")
            self.assertEqual(len(list(deep5.read_records(deep5.DATA / "pmc" / "HTN_meta.jsonl"))), 1)
            self.assertEqual((res["open_access"], res["with_fulltext_sections"]), (1, 1))
            self.assertEqual(res["abstract_vs_fulltext"]["gap_in_abstract"], 0)
            self.assertEqual(res["abstract_vs_fulltext"]["gap_in_fulltext"], 1)


if __name__ == "__main__":
    unittest.main()
