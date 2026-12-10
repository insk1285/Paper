import unittest
from src.icd_evidence_guard import audit, disposition

class EvidenceGuardTests(unittest.TestCase):
    def test_pqtl_not_eqtl(self):
        self.assertEqual(disposition('tissue_eqtl', {'source': 'pQTL registry'}), 'exclude_wrong_modality')
    def test_exact_protein_role_unverified(self):
        self.assertEqual(disposition('pqtl', {'source': 'pQTL registry'}), 'protein_qtl_registry_only')
    def test_generic_qtl_conditional(self):
        for role in ['target_qtl', 'exposure_qtl', 'replication_qtl']:
            self.assertEqual(disposition(role, {'source': 'pQTL registry'}), 'conditional_protein_qtl_option')
    def test_geo_not_spatial_evidence(self):
        self.assertEqual(disposition('spatial', {'source': 'GEO', 'metadata_hits': 545}), 'generic_series_metadata_only')
    def test_missing_gwas_not_zero(self):
        self.assertEqual(disposition('outcome_gwas', {'source': 'GWAS Catalog', 'status': 'source_unavailable'}), 'source_unavailable_not_zero')
    def test_association_not_causality(self):
        self.assertEqual(disposition('target_qtl', {'source': 'Open Targets'}), 'association_metadata_not_causal_evidence')
    def test_audit_holds_all_roles(self):
        p = {'code': 'H40', 'question': 'eqtl_tissue', 'requirements': [
            {'role': 'tissue_eqtl', 'metadata': [{'source': 'pQTL registry'}, {'source': 'GEO'}]},
            {'role': 'outcome_gwas', 'metadata': []}]}
        r = audit([p]); self.assertEqual(r['summary']['roles'], 2)
        self.assertEqual(r['summary']['verified_roles'], 0)
        self.assertEqual(r['summary']['metadata_dispositions']['exclude_wrong_modality'], 1)
        self.assertTrue(all(x['status'] == 'hold' for x in r['roles']))
        self.assertFalse(any(x['verified_for_role'] for x in r['roles']))
        self.assertEqual(p['requirements'][0]['metadata'][0]['source'], 'pQTL registry')
    def test_duplicate_packet_rejected(self):
        p = {'code': 'H40', 'question': 'x', 'requirements': []}
        with self.assertRaises(ValueError): audit([p, p])
    def test_duplicate_role_rejected(self):
        p = {'code': 'H40', 'question': 'x', 'requirements': [{'role': 'x'}, {'role': 'x'}]}
        with self.assertRaises(ValueError): audit([p])
if __name__ == '__main__':
    unittest.main()
