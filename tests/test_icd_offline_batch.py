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

    def test_full_scope_retains_every_code(self):
        from icd_full_scope import scope_rows
        raw=[dict(code="A00",label="A",chapter="I",parent="block",non_disease_or_special=False),
             dict(code="A01",label="B",chapter="I",parent="block",non_disease_or_special=False),
             dict(code="U08",label="C",chapter="XXII",parent="block",non_disease_or_special=True),
             dict(code="U07",label="Emergency use of U07",chapter="XXII",parent="block",non_disease_or_special=True),
             dict(code="U13",label="Emergency use of U13",chapter="XXII",parent="block",non_disease_or_special=True)]
        plan={"rows":[raw[0]|{"query_base":"candidate","mapping_status":"seed_candidate"}]}
        review=[dict(code=r["code"],baseline_clean=True,mapping_status="unreviewed") for r in raw]
        audit=[dict(code=r["code"],decision="review") for r in raw]
        rows=scope_rows({"rows":raw},plan,review,shortlist(plan,review,[]),audit)
        self.assertEqual({r["code"] for r in rows},{"A00","A01","U07","U08","U13"})
        status={r["code"]:r["scope_status"] for r in rows}
        self.assertEqual(status,{"A00":"provisional_query_ready","A01":"mapping_review_required",
            "U07":"mapping_review_required","U08":"special_scope_review","U13":"placeholder_excluded"})
        byc={r["code"]:r for r in rows}
        self.assertEqual(byc["U07"]["label"],"COVID-19")
        self.assertEqual(byc["U07"]["research_track"],"disease_mechanism_clinical")
        self.assertFalse(byc["U13"]["in_denominator"])
        self.assertIsNone(byc["U08"]["query_base"])
        self.assertTrue(all(not r["novelty_validated"] for r in rows))

    def test_query_aliases_and_no_dispatch(self):
        from icd_full_scope import grouped_queries
        q=grouped_queries({"code":"A00","query_base":"cholera[tiab]"},"2026-12-09")
        self.assertEqual(sum(len(r["metrics"]) for r in q),51)
        self.assertEqual(len({r["query"] for r in q}),len(q))
        self.assertTrue(all(r["dispatch_status"]=="hold_pending_checkpoint_reconciliation" for r in q))
        self.assertTrue(any(set(r["metrics"])>={"precision:2021_2025","question:recent_total"} for r in q))
