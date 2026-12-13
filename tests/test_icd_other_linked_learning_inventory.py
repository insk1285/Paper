import unittest
from icd_other_linked_learning_inventory import classify
class OtherLinkedRoutingTests(unittest.TestCase):
    def test_missing_and_integrity_not_scientific(self):
        self.assertEqual(classify(None,False,{"A00"},{"A00"}),"metadata_missing_retry")
        self.assertEqual(classify({"publication_types":["Retracted Publication"]},False,{"A00"},{"A00"}),"integrity_context_review")
    def test_reuse_and_scope_priority(self):
        self.assertEqual(classify({},True,{"A00"},{"A00"}),"existing_digest_abstract_reuse_first")
        self.assertEqual(classify({},False,{"A00"},{"A00"}),"acquire_singleton_missing_academic_scope")
        self.assertEqual(classify({},False,set(),{"A00"}),"acquire_other_mapped_context")
        self.assertEqual(classify({},False,set(),set()),"unmapped_or_special_scope_review")
if __name__=="__main__":unittest.main()
