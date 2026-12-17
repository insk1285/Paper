import gzip, json, tempfile, unittest
from pathlib import Path

import icd_archive_gap_statements as m

XML = b"""<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>11</PMID><Article>
<Journal><JournalIssue><PubDate><Year>2024</Year></PubDate></JournalIssue></Journal>
<ArticleTitle>Pneumothorax <i>bleb</i> study</ArticleTitle><Abstract>
<AbstractText Label="BACKGROUND" NlmCategory="BACKGROUND">The mechanism of bleb formation remains unclear.</AbstractText>
<AbstractText Label="METHODS" NlmCategory="METHODS">We sequenced 10 blebs.</AbstractText>
<AbstractText Label="CONCLUSIONS" NlmCategory="CONCLUSIONS">To our knowledge this is the first study. Larger single-cell studies are needed.</AbstractText>
</Abstract></Article><PublicationTypeList><PublicationType>Journal Article</PublicationType></PublicationTypeList></MedlineCitation></PubmedArticle></PubmedArticleSet>"""


class T(unittest.TestCase):
    def test_parse_and_statements(self):
        r = m.parse_efetch(XML)[0]
        self.assertEqual((r["pmid"], r["year"], r["title"]), ("11", "2024", "Pneumothorax bleb study"))
        st = m.statements(r)
        secs = {(s["section"], tuple(s["categories"])) for s in st}
        self.assertIn(("background", ("unknown",)), secs)
        self.assertIn(("conclusion", ("first_claim",)), secs)
        call = [s for s in st if "call_for_research" in s["categories"]][0]
        self.assertTrue(m.remaining(call))
        self.assertIn("single_cell", call["topics"])
        self.assertFalse(m.remaining([s for s in st if s["section"] == "background"][0]))

    def test_positive_statements_not_gaps(self):
        for t in ["The diagnosis is established by biopsy.", "Cases were defined by ICD codes.", "Patients were explored."]:
            self.assertFalse(any(rx.search(t) for k, rx in m.RX.items() if k != "first_claim"), t)
        for t in ["Its role is not well understood.", "The pathogenesis remains poorly understood.", "These findings warrant further validation.", "Prospective studies should be conducted; mechanisms should be further investigated."]:
            self.assertTrue(any(rx.search(t) for rx in m.RX.values()), t)

    def test_unlabelled_position(self):
        self.assertEqual(m.section_of("", 0, 8), "background")
        self.assertEqual(m.section_of("", 7, 8), "conclusion")

    def test_aggregate(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "a.jsonl.gz"
            with gzip.open(p, "wt") as f:
                f.write(json.dumps(m.parse_efetch(XML)[0]) + "\n")
            s = m.aggregate({"11": ["J93"]}, p, Path(d) / "out", "complete")
            self.assertEqual(s["with_abstract"], 1)
            b = json.loads((Path(d) / "out" / "by_code.json").read_text())["J93"]
            self.assertEqual((b["papers_remaining_gap"], b["papers_background_gap"], b["papers_first_claim"]), (1, 1, 1))


if __name__ == "__main__":
    unittest.main()
