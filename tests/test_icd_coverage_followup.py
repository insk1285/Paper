import unittest
from icd_coverage_followup import candidate_codes, summarize


class FollowupTests(unittest.TestCase):
    def test_candidate_codes_keep_curated_order_unique(self):
        s = {"robust_candidates": [{"code": "K56"}, {"code": "J93"}, {"code": "K56"}, {"code": "M40"}]}
        self.assertEqual(candidate_codes(s, {"K56", "M40"}), ["K56", "M40"])

    def test_summarize_counts_remaining_gaps(self):
        rec = {"pmid": "1", "year": "2024", "abstract": [
            {"label": "BACKGROUND", "text": "The mechanism remains unclear."},
            {"label": "CONCLUSIONS", "text": "Further studies are needed to validate these findings."}]}
        out = summarize({"K56": ["1", "2"]}, {"1": rec, "2": {"pmid": "2", "year": "2023", "abstract": []}})
        b = out["K56"]
        self.assertEqual((b["sampled"], b["with_abstract"], b["papers_remaining_gap"], b["papers_background_gap"]), (2, 1, 1, 1))
        self.assertEqual(b["remaining_gap_share"], 1.0)


if __name__ == "__main__":
    unittest.main()
