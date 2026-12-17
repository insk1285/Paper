import unittest

import icd_archive_candidate_link as m


class T(unittest.TestCase):
    def test_link(self):
        index = [{"pmid": "1", "links": [{"code": "L03"}]},
                 {"pmid": "2", "links": [{"code": "E11"}], "archived_titles": ["Pneumothorax GWAS in adults"]},
                 {"pmid": "3", "links": [{"code": "E11"}]}]
        recs = [{"pmid": "1", "title": "Transcriptome of skin", "abstract_available": True},
                {"pmid": "3", "title": "Diabetes"}]
        r = m.link(index, recs, {"1", "9"})
        self.assertEqual(r["corpus_overlap"], ["1"])
        c = r["candidates"]
        self.assertEqual(c["CG_L03_cellulitis_host_response_omics"]["records"][0]["omics_flags"], ["transcriptomics"])
        j = c["CG_J93_pneumothorax_bleb_tissue_omics"]
        self.assertEqual(j["n"], 1)
        self.assertEqual(j["records"][0]["match"], "+text")
        self.assertEqual(j["omics_tally"]["gwas"], 1)

    def test_load_dict(self):
        import json, tempfile, os
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "x.json")
            json.dump({"5": {"title": "a"}}, open(p, "w"))
            self.assertEqual(m.load_list(p)[0]["pmid"], "5")


if __name__ == "__main__":
    unittest.main()
