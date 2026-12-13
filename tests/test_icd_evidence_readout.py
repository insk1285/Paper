import unittest
from icd_evidence_readout import diagnose,review
class Readout(unittest.TestCase):
    def test_diagnostics(self):
        for message,expected in [("HTTP Error 429: Too Many Requests","http_429"),("incomplete or duplicate efetch","efetch_record_identity_or_completeness"),("timed out","timeout"),("unexpected XML","unexpected_xml")]:
            d=diagnose({"stop":"source_stop","source_error":message})
            self.assertEqual(d["category"],expected);self.assertFalse(d["automatic_retry_allowed"])
        self.assertFalse(diagnose({"stop":"in_flight"})["automatic_retry_allowed"])
    def test_review_preserves_query_link_not_claim(self):
        index={"1":{"links":[{"code":"A00"},{"code":"A00"}]}}
        records={"1":{"pmid":"1","source":"https://pubmed.ncbi.nlm.nih.gov/1/","title":"Study",
                 "abstract_available":True,"method_term_cues":["mr"],"abstract_mechanism_cues":["inflammation"],
                 "limitation_term_cues":["validation_needed"]}}
        manifest={"rows":[{"code":"A00","label":"Cholera","chapter":"I","non_disease_or_special":False}]}
        rows,priority=review(index,records,manifest)
        self.assertEqual(rows[0]["sampled_pmids"],1);self.assertEqual(rows[0]["limitation_candidate_pmids"],["1"])
        self.assertFalse(rows[0]["validated_disease_evidence"]);self.assertFalse(priority[0]["validated_novelty"])

    def test_candidate_packet_direct_query_not_broad_disease_hit(self):
        from icd_evidence_readout import candidate_packets
        g={"code":"A00","label":"Cholera","technology":"gwas","observed":2,"expected":20,"ratio":.1,
           "leave_one_out_all_supported":True,"same_chapter":{"status":"insufficient_peers"},"metric_source":{"query_sha256":"exact"}}
        index={"1":{"links":[{"code":"A00","metric":"tech_gwas","query_sha256":"exact"}]},
               "2":{"links":[{"code":"A00","metric":"total"}]},
               "3":{"links":[{"code":"A01","metric":"tech_gwas","query_sha256":"exact"}]}}
        rows=candidate_packets({"candidate_gaps":[g]},index,{"1":{"title":"Study","abstract_available":True}})
        self.assertEqual(rows[0]["exact_technology_query_pmids"],1)
        self.assertEqual(rows[0]["all_disease_linked_pmids"],2)
        self.assertEqual(rows[0]["abstract_available_exact_query_pmids"],1)
        self.assertEqual(len(rows[0]["dataset_roles"]),3)
        self.assertFalse(rows[0]["validated_novelty"])

    def test_collection_diagnostic_preserves_expansion_hold(self):
        from icd_evidence_readout import collection_diagnostic
        e={"stop":"source_stop","source_error":{"error":"'count'"},"in_flight_scope":"literal","in_flight_query_sha256":"x"}
        result=collection_diagnostic({"stop":"complete"},e,{"stop":"batch_limit"},[[{"query_sha256":"x","code":"F20","metrics":["question:gwas_eas_component_2"]}]])
        self.assertTrue(result["requires_source_review"])
        self.assertFalse(result["automatic_retry_allowed"])
        self.assertEqual(result["expansion_hold"]["code"],"F20")
        self.assertEqual(result["expansion_hold"]["category"],"esearch_missing_count")
        self.assertEqual(result["expansion_hold"]["query_identity_matches"],1)
        self.assertFalse(collection_diagnostic({"stop":"complete"},{"stop":"batch_limit"},{"stop":"batch_limit"},[])["requires_source_review"])

    def test_collection_diagnostic_preserves_paper_http_400(self):
        from icd_evidence_readout import collection_diagnostic
        from icd_paper_corpus import batch_sha256
        p={"stop":"source_stop","source_error":"HTTP Error 400: Bad Request","in_flight_pmids":["12","34"],
           "source_diagnostic":{"retry_after_present":True,"response_prefix_sha256":"x","source_body_category":"bad_request_notice"}}
        d=collection_diagnostic({"stop":"complete"},{"stop":"batch_limit"},p,[])
        self.assertTrue(d["requires_source_review"])
        self.assertFalse(d["automatic_retry_allowed"])
        self.assertEqual(d["paper_hold"]["http_status"],400)
        self.assertEqual(d["paper_hold"]["request_batch_sha256"],batch_sha256(["12","34"]))
        self.assertTrue(d["paper_hold"]["retry_after_present"])
