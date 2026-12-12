import unittest
from icd_literal_collection import shared_queue,combine,summary
class LiteralCollectionTests(unittest.TestCase):
    def rows(self,prefix,n):
        return [{"query_sha256":prefix+str(i)} for i in range(n)]
    def test_shared_budget_and_reservation(self):
        q=shared_queue(self.rows("a",500),self.rows("b",500))
        self.assertEqual(len(q),400)
        self.assertEqual(sum(k=="literal" for k,_ in q),80)
        self.assertEqual(sum(k=="existing" for k,_ in q),320)
        self.assertEqual(len(shared_queue([],self.rows("b",500))),400)
        self.assertEqual(sum(k=="existing" for k,_ in shared_queue(self.rows("a",500),self.rows("b",10))),390)
    def test_reviewed_first_and_duplicates(self):
        q=shared_queue(self.rows("a",500),self.rows("b",500),first="b123")
        self.assertEqual(q[0][1]["query_sha256"],"b123")
        self.assertEqual(sum(k=="literal" for k,_ in q),80)
        with self.assertRaises(ValueError):shared_queue(self.rows("a",3),self.rows("a",3))
        with self.assertRaises(ValueError):shared_queue(self.rows("a",3),[],first="b1")
    def test_separate_comparison_pools(self):
        m={"comparisons":[{"code":"A01"}],"candidate_gaps":[]}
        l={"comparisons":[{"code":"A02","comparison_scope":"literal_only"}],"candidate_gaps":[]}
        self.assertEqual([r["comparison_scope"] for r in combine(m,l)["comparisons"]],["mapped_provisional","literal_only"])
        with self.assertRaises(ValueError):combine(m,m)
    def test_old_checkpoint_has_no_active_literal_plan(self):
        self.assertFalse(summary(None,{})["active"])
        self.assertEqual(summary(None,{})["new_queries_returned"],0)
