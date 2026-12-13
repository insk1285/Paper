import unittest,tempfile,json
from pathlib import Path
from unittest.mock import patch
from icd_source_access import parse_search,xml_receipt,run,inventory
class AccessTest(unittest.TestCase):
    def setUp(self):
        self.batch=[{"pmid":"1","doi":"10.1/a","source_evidence_sha256":"a"},{"pmid":"2","doi":"","source_evidence_sha256":"b"}]
    def data(self,*rows):return {"hitCount":len(rows),"resultList":{"result":list(rows)}}
    def row(self,**kw):return {"id":"1","source":"MED","doi":"10.1/a","pmcid":"PMC1","isOpenAccess":"Y","inEPMC":"Y"}|kw
    def test_exact_identity_and_missing_provider(self):
        a,b=parse_search(self.data(self.row()),self.batch,"hash","now")
        self.assertTrue(a["xml_fetch_allowed"])
        self.assertEqual(b["access_status"],"not_found_in_provider")
        self.assertFalse(b["xml_fetch_allowed"])
    def test_non_oa_not_xml(self):
        a,_=parse_search(self.data(self.row(isOpenAccess="N")),self.batch,"h","now")
        self.assertEqual(a["access_status"],"pmc_readable_check_rights_no_bulk_xml")
    def test_doi_conflict_not_download(self):
        a,_=parse_search(self.data(self.row(doi="10.1/b")),self.batch,"h","now")
        self.assertEqual(a["access_status"],"doi_disagreement_review")
        self.assertFalse(a["xml_fetch_allowed"])
    def test_unexpected_duplicate_and_truncated(self):
        for d in (self.data(self.row(id="999")),self.data(self.row(),self.row()),self.data(self.row(source="PPR")),{"hitCount":2,"resultList":{"result":[self.row()]}}):
            with self.assertRaises(ValueError):parse_search(d,self.batch,"h","now")
    def xml(self,lic="https://creativecommons.org/licenses/by/4.0/",pmid="1"):
        return (f'<article xmlns:xlink="http://www.w3.org/1999/xlink"><front><article-meta><article-id pub-id-type="pmid">{pmid}</article-id><article-id pub-id-type="pmc">1</article-id><article-id pub-id-type="doi">10.1/a</article-id><permissions><license xlink:href="{lic}"/></permissions></article-meta></front><body><sec id="s1"><title>Methods</title><p>test</p></sec></body></article>').encode()
    def test_xml_license_identity_and_no_appraisal(self):
        a,_=parse_search(self.data(self.row()),self.batch,"h","now")
        r=xml_receipt(a,self.xml())
        self.assertTrue(r["saved"]);self.assertFalse(r["full_text_reviewed"])
        self.assertEqual(r["sections"][0]["title"],"Methods")
        with self.assertRaises(ValueError):xml_receipt(a,self.xml(pmid="9"))
        r=xml_receipt(a,self.xml(lic="https://example.org/unknown"))
        self.assertFalse(r["saved"])
        self.assertEqual(r["status"],"license_review_required")
    def test_hold_never_automatically_retries(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);cp=p/"cp.json";cp.write_text(json.dumps({"version":1,"records":{},"source_hold":{"type":"HTTPError","http_status":429}}))
            with patch("icd_source_access.inventory",return_value=(1,[])),patch("icd_source_access.lookup") as fetch:
                with self.assertRaises(ValueError):run(p,p/"out",cp,10,True)
                fetch.assert_not_called()
    def test_offline_retains_pending_without_network(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);cp=p/"cp.json"
            items=[self.batch[0]|{"scope_tasks":[{"code":"M41"}]}]
            with patch("icd_source_access.inventory",return_value=(1,items)),patch("icd_source_access.lookup") as fetch:
                r=run(p,p/"out",cp,10,False)
                self.assertEqual(r["pending_source_lookup"],1)
                self.assertIsNone(r["fixed_paper_quota"])
                fetch.assert_not_called()

    def test_cloud_pmcid_alias_and_conflict(self):
        a,_=parse_search(self.data(self.row()),self.batch,"h","now")
        raw=self.xml().replace(b'pub-id-type="pmc">1',b'pub-id-type="pmcid">PMC1')
        self.assertTrue(xml_receipt(a,raw)["saved"])
        raw=raw.replace(b'<article-id pub-id-type="pmid">',b'<article-id pub-id-type="pmc">2</article-id><article-id pub-id-type="pmid">')
        with self.assertRaises(ValueError):xml_receipt(a,raw)
