import unittest
from icd_mapping_expansion import packet, text_variants, disposition

class MappingExpansionTests(unittest.TestCase):
    def test_qualifiers_preserved(self):
        r=text_variants("Other specified haemolytic anaemias")
        self.assertEqual(r[0]["term"],"Other specified haemolytic anaemias")
        self.assertEqual(r[1]["term"],"Other specified hemolytic anemias")
        self.assertTrue(all(not x["validated"] for x in r))
    def test_reserved_and_special_tracks(self):
        lex={"mesh_candidates":[]}
        ont={"status":"special_scope_review","mondo_ids":[],"ontology_mesh_ids":[],"exact_chains":[],"subcategory_evidence":[]}
        base=dict(code="U07",label="Emergency use of U07",chapter="XXII",parent="U00-U49",non_disease_or_special=True)
        p=packet(base,lex,ont,None,{"decision":"special_scope_review"})
        self.assertEqual(p["mapping_status"],"reserved_scope_review")
        self.assertIsNone(p["literal_draft"])
        p=packet(base|{"code":"U09","label":"Post COVID-19 condition"},lex,ont,None,{"decision":"special_scope_review"})
        self.assertEqual(p["literal_draft"],'"Post COVID-19 condition"[tiab]')
        self.assertFalse(p["validated_mapping"])
    def test_scope_v2_covid_and_placeholders(self):
        lex={"mesh_candidates":[]}
        ont={"status":"special_scope_review","mondo_ids":[],"ontology_mesh_ids":[],"exact_chains":[],"subcategory_evidence":[]}
        base=dict(code="U07",label="Emergency use of U07",chapter="XXII",parent="U00-U49",non_disease_or_special=True)
        audit={"decision":"special_scope_review"}
        p=packet(base,lex,ont,None,audit,scope_v2=True)
        self.assertEqual((p["label"],p["who_label"]),("COVID-19","Emergency use of U07"))
        self.assertEqual(p["research_track"],"disease_mechanism_clinical")
        self.assertEqual(p["literal_draft"],'"COVID-19"[tiab]')
        self.assertTrue(p["in_denominator"])
        self.assertTrue(p["dispatch_status"].startswith("hold"))
        p=packet(base|{"code":"U13","label":"Emergency use of U13"},lex,ont,None,audit,scope_v2=True)
        self.assertEqual(p["mapping_status"],"placeholder_excluded")
        self.assertFalse(p["in_denominator"])
        self.assertIsNone(p["literal_draft"])
        p=packet(base|{"code":"U08","label":"Personal history of COVID-19"},lex,ont,None,audit,scope_v2=True)
        self.assertEqual(p["research_track"],"special_purpose_scope_review")
    def test_reconciliation_holds_and_conflict(self):
        clean={"clean":True,"count":10}
        self.assertEqual(disposition([clean],["precision:total"]),"existing_checkpoint_plan")
        self.assertEqual(disposition([clean],[]),"archive_clean_reuse_review")
        self.assertEqual(disposition([clean,{"clean":True,"count":11}],[]),"archive_count_conflict")
        self.assertEqual(disposition([clean,{"clean":False}],[]),"archive_warning_or_error_review")
        self.assertEqual(disposition([],[]),"no_archived_match")
