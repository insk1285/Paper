import hashlib,unittest
from icd_origin_comparison import route,source_pointer,POLICY
from icd_clinical_pipeline import load

class OriginComparisonTests(unittest.TestCase):
    def test_routes_are_not_exclusions(self):
        r={"background_pmids":[],"post_start_exact_nct_pmids":[],"core_result_candidate_pmids":[],"pre_start_result_label_conflict_pmids":[]}
        self.assertEqual(route(r),"additional_source_discovery_required")
        self.assertEqual(route({**r,"background_pmids":["1"]}),"earlier_background_only")
        self.assertEqual(route({**r,"background_pmids":["1"],"post_start_exact_nct_pmids":["2"]}),"earlier_background_and_post_start_nct")
        self.assertEqual(route({**r,"background_pmids":["1"],"post_start_exact_nct_pmids":["2"],"core_result_candidate_pmids":["2"]}),"earlier_background_and_core_result_candidate")
    def test_single_arm_and_secondary_cautions(self):
        r={"pmid":"1","title":"Updated single-arm trial","source_url":"https://pubmed.ncbi.nlm.nih.gov/1/","timing":"post_start_nonoverlap","original_reference_roles":["RESULT"],"route":"single_nct_structured_result_candidate","source_xml_sha256":"h","source_attribution":None}
        record={"source_xml_sha256":"h","abstract_sections":[{"label":"RESULTS","category":"RESULTS","text":"data"}]}
        p=source_pointer(r,record)
        self.assertEqual(len(p["title_cautions"]),2)
        self.assertFalse(p["scientific_claim_validated"])
        self.assertEqual(p["section_locators"][0]["text_sha256"],hashlib.sha256(b"data").hexdigest())
        with self.assertRaises(ValueError):source_pointer(r,{**record,"source_xml_sha256":"different"})
    def test_curated_termination_not_failure(self):
        p=load(POLICY)
        self.assertEqual(len(p["appraisals"]),len({r["nct_id"] for r in p["appraisals"]}))
        self.assertTrue(all(not r["novelty_validated"] and not r["research_ready"] for r in p["appraisals"]))
        n=next(r for r in p["appraisals"] if r["nct_id"]=="NCT01892345")
        self.assertEqual(n["registry_status"],"TERMINATED")
        self.assertEqual(n["outcome_status"],"positive_primary_result_despite_terminated_registry")
        self.assertEqual(len(p["additional_source_reviews"]),len({(x["registry"],x["record_index"],x["pmid"]) for x in p["additional_source_reviews"]}))

if __name__=="__main__":unittest.main()
