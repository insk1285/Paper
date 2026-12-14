import unittest

import icd_candidate_data_check as m


class T(unittest.TestCase):
    def test_cellxgene_filter(self):
        cols = [{"name": "A", "doi": "x", "datasets": [
            {"title": "skin", "disease": [{"label": "cellulitis"}], "tissue": [{"label": "skin"}], "cell_count": 10},
            {"title": "other", "disease": [{"label": "normal"}]}]},
                {"name": "B", "datasets": [{"disease": [{"label": "asthma"}]}]}]
        h = m.cellxgene_matches(cols, ["Cellulitis"])
        self.assertEqual([c["collection"] for c in h], ["A"])
        self.assertEqual(len(h[0]["datasets"]), 1)

    def test_queries_well_formed(self):
        for spec in m.CANDIDATES.values():
            for q in list(spec["geo"].values()) + list(spec["pubmed"].values()):
                self.assertEqual(q.count("("), q.count(")"))
                self.assertEqual(q.count('"') % 2, 0)
        self.assertNotIn("tech_clinical_trial", m.CANDIDATES["CG_J93_pneumothorax"]["pubmed"])


if __name__ == "__main__":
    unittest.main()
