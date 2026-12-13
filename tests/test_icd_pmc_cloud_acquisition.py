import unittest
from icd_pmc_cloud_acquisition import evaluate,version_prefix
class CloudAcquisitionTest(unittest.TestCase):
    def setUp(self):
        self.r={"pmid":"1","pmcid":"PMC10","doi":"10.1/a"}
        self.m={"pmid":1,"pmcid":"PMC10","version":2,"doi":"10.1/a","is_pmc_openaccess":True,"is_retracted":False,"license_code":"CC BY","xml_url":"s3://pmc-oa-opendata/PMC10.2/PMC10.2.xml?md5="+"a"*32}
    def test_exact_version_license(self):
        status,obj=evaluate(self.r,"PMC10.2/",self.m)
        self.assertEqual(status,"permitted_xml")
        self.assertEqual(obj["md5"],"a"*32)
    def test_license_not_inferred_from_OA(self):
        status,obj=evaluate(self.r,"PMC10.2/",self.m|{"license_code":"CC BY-NC"})
        self.assertEqual(status,"license_review_required");self.assertIsNone(obj)
    def test_retracted_not_downloaded(self):
        self.assertEqual(evaluate(self.r,"PMC10.2/",self.m|{"is_retracted":True})[0],"retraction_review")
    def test_conflicting_identity(self):
        for edit in ({"pmid":2},{"version":1},{"doi":"10.1/b"},{"xml_url":"s3://other/PMC10.2/PMC10.2.xml?md5="+"a"*32}):
            with self.assertRaises(ValueError):evaluate(self.r,"PMC10.2/",self.m|edit)
    def test_version_listing(self):
        raw=b'<ListBucketResult xmlns="http://s3.amazonaws.com/doc/2006-03-01/"><IsTruncated>false</IsTruncated><CommonPrefixes><Prefix>PMC10.2/</Prefix></CommonPrefixes><CommonPrefixes><Prefix>PMC10.10/</Prefix></CommonPrefixes></ListBucketResult>'
        self.assertEqual(version_prefix("PMC10",raw),"PMC10.10/")
        with self.assertRaises(ValueError):version_prefix("PMC10",raw.replace(b'false',b'true'))
