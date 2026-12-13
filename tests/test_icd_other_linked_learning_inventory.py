import unittest
import json, http.client
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from icd_other_linked_learning_inventory import acquire,validate_resume,canonical_ids_sha,hash_file,fetch_abstract_batch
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

    def test_resume_keeps_prefix_and_only_requests_remainder(self):
        with TemporaryDirectory() as d:
            root=Path(d);prior=root/"prior";prior.mkdir();inv=root/"inv";inv.mkdir()
            ids=["1","2","3","4"]
            def record(i):return {"pmid":i,"abstract_sections":[{"text":"source"}],"source_xml_sha256":"a"*64}
            def put(p,o):p.write_text(json.dumps(o),encoding="utf-8")
            put(inv/"priority_abstract_ids.json",ids);put(inv/"summary.json",{"priority_abstract_pmids":4})
            ck={"expected":4,"attempted":2,"returned":2,"abstracts_present":2,"complete":False}
            put(prior/"checkpoint.json",ck)
            p=prior/"abstract_records.jsonl";p.write_text("".join(json.dumps(record(i))+"\\n" for i in ids[:2]).replace("\\n","\n"),encoding="utf-8")
            receipt={**ck,"priority_ids_canonical_sha256":canonical_ids_sha(ids),"prior_records_sha256":hash_file(p),"prior_checkpoint_sha256":hash_file(prior/"checkpoint.json")}
            rp=root/"receipt.json";put(rp,receipt)
            self.assertEqual(validate_resume(ids,prior,receipt)[0],2)
            with patch("icd_other_linked_learning_inventory.fetch_abstract_batch",return_value={i:record(i) for i in ids[2:]}) as f:
                acquire(inv,root/"out",prior,rp)
                f.assert_called_once_with(ids[2:])
            self.assertEqual(json.loads((root/"out/summary.json").read_text())["returned"],4)
            self.assertEqual(len((root/"out/abstract_records.jsonl").read_text().splitlines()),4)
            p.write_text(p.read_text()+" ",encoding="utf-8")
            with self.assertRaises(ValueError):validate_resume(ids,prior,receipt)
    def test_incomplete_read_bounded_retry(self):
        with patch("icd_other_linked_learning_inventory.requests",side_effect=[http.client.IncompleteRead(b""),b"<PubmedArticleSet/>"]) as r, patch("icd_other_linked_learning_inventory.time.sleep"):
            self.assertEqual(fetch_abstract_batch(["1"]),{})
            self.assertEqual(r.call_count,2)
        with patch("icd_other_linked_learning_inventory.requests",side_effect=http.client.IncompleteRead(b"")) as r, patch("icd_other_linked_learning_inventory.time.sleep"):
            with self.assertRaises(http.client.IncompleteRead):fetch_abstract_batch(["1"])
            self.assertEqual(r.call_count,3)

if __name__=="__main__":unittest.main()
