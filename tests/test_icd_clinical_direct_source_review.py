import unittest
from icd_clinical_direct_source_review import trial_interval,publication_interval,timing,source_route,parse_abstracts

class DirectClinicalReviewTests(unittest.TestCase):
    def test_date_bounds(self):
        self.assertEqual(timing({"pubdate":"2020 Jan"},"2020-02"),"pre_start_nonoverlap")
        self.assertEqual(timing({"pubdate":"2020 Feb"},"2020-02"),"overlap_or_same_day")
        self.assertEqual(timing({"pubdate":"2020 Mar-Apr"},"2020-02"),"post_start_nonoverlap")
        self.assertEqual(timing({"pubdate":"2020","epubdate":"2019 Dec"},"2020-01"),"pre_start_nonoverlap")
        self.assertEqual(timing({"pubdate":"2020 Jan"},"2020"),"overlap_or_same_day")
        self.assertEqual(timing({"pubdate":"2020 Dec-Jan"},"2020-02"),"unresolved_date_bounds")
        self.assertIsNone(trial_interval("2020-02-30"))
        self.assertIsNone(publication_interval("2020 Foo-Bar"))
        self.assertEqual(timing({"pubdate":"2020 Jan 1"},"2020-01-01"),"overlap_or_same_day")
    def test_source_roles(self):
        n="NCT12345678";m={"title":"Clinical trial","publication_types":["Randomized Controlled Trial"]}
        self.assertEqual(source_route(n,m,{"RESULT"},"pre_start_nonoverlap",{}),"pre_start_result_label_conflict_review")
        self.assertEqual(source_route(n,m,{"BACKGROUND"},"pre_start_nonoverlap",{}),"pre_start_rationale_or_context_review")
        self.assertEqual(source_route(n,m,{"RESULT"},"post_start_nonoverlap",{"registered_nct_ids":[n]}),"post_start_exact_nct_primary_or_secondary_source_review")
        self.assertEqual(source_route(n,m,{"RESULT"},"post_start_nonoverlap",{"registered_nct_ids":["NCT87654321"]}),"post_start_other_nct_mentioned_review")
        self.assertEqual(source_route(n,{**m,"publication_types":["Retracted Publication"]},{"RESULT"},"post_start_nonoverlap",{}),"correction_or_retraction_context_review")
    def test_xml_scope(self):
        xml=b"""<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>1</PMID><Article><Abstract><AbstractText Label="RESULTS" NlmCategory="RESULTS">Text <i>with</i> NCT12345678.</AbstractText></Abstract><DataBankList><DataBank><AccessionNumberList><AccessionNumber>NCT12345678</AccessionNumber></AccessionNumberList></DataBank></DataBankList></Article></MedlineCitation></PubmedArticle></PubmedArticleSet>"""
        r=parse_abstracts(xml,["1"])["1"]
        self.assertEqual(r["abstract_sections"][0]["text"],"Text with NCT12345678.")
        self.assertEqual(r["registered_nct_ids"],["NCT12345678"])
        self.assertEqual(len(r["source_xml_sha256"]),64)
        with self.assertRaises(ValueError):parse_abstracts(xml,["2"])

if __name__=="__main__":unittest.main()
