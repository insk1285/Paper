import unittest
from icd_completed_priority_scope import validate,route_for
from icd_other_linked_learning_inventory import canonical_ids_sha
class CompletedPriorityTest(unittest.TestCase):
    def test_exact_missing_and_abstract_states(self):
        ids=["1","2","3"]
        records=[{"pmid":"1","source_xml_sha256":"a"*64,"abstract_sections":[{"text":"source"}]},
                 {"pmid":"2","source_xml_sha256":"b"*64,"abstract_sections":[]}]
        s={"expected":3,"attempted":3,"complete":True,"priority_ids_canonical_sha256":canonical_ids_sha(ids),
           "returned":2,"xml_missing":1,"abstracts_present":1,"xml_without_abstract":1}
        a,p,m=validate(ids,records,s,["3"])
        self.assertEqual(p,{"1"});self.assertEqual(m,{"3"})
        with self.assertRaises(ValueError):validate(ids,records,s,["2"])
        with self.assertRaises(ValueError):validate(ids,records+[records[0]],s,["3"])
    def test_acquisition_never_approves_science(self):
        self.assertEqual(route_for("retrieve_and_scope_academic_sources",True),"new_abstract_candidates_scope_review")
        self.assertEqual(route_for("retrieve_and_scope_academic_sources",False),"retrieve_and_scope_academic_sources")
        self.assertEqual(route_for("move_on_existing_overlap",True),"move_on_existing_overlap")
if __name__=="__main__":unittest.main()
