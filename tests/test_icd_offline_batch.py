import unittest
from icd_offline_batch import paper_identity, shortlist, GAP_TYPES
class OfflineBatchTests(unittest.TestCase):
    def test_identity_transitive(self):
        rows=[{"pmid":"1"},{"pmid":"1","doi":"10/a"},{"doi":"https://doi.org/10/A"},{"title":"same"},{"title":"same"}]
        self.assertEqual(sorted(map(len,paper_identity(rows))),[1,1,3])
    def test_shortlist_unique_balanced_and_bounded(self):
        plan={"rows":[dict(code=c,label=c,chapter=ch,parent="block",mapping_status="seed_candidate") for c,ch in [("H40","VII"),("A00","I"),("A01","I"),("C34","II"),("J45","X")]]}
        review=[dict(code=r["code"],baseline_clean=True) for r in plan["rows"]]
        rows=shortlist(plan,review,[],4)
        self.assertEqual(len(rows),4)
        self.assertEqual([r["code"] for r in rows][:3],["H40","J45","C34"])
        self.assertEqual(len({r["code"] for r in rows}),4)
        self.assertTrue(all(not r["mapping_validated"] for r in rows))
    def test_question_taxonomy(self):
        self.assertEqual(len(GAP_TYPES),12)
        self.assertEqual(GAP_TYPES["omics_independent_validation"],"validation")
