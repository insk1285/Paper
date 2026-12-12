import unittest
from icd_subtype_research import build,load_features
from icd_molecular_subtype import references,extract,VERSION
class SubtypeResearch(unittest.TestCase):
    def test_source_lineage_and_distinct_classifiers(self):
        refs=[r for r in references() if r["id"].startswith("ad_")]
        self.assertEqual(len(refs),2)
        manifest={"rows":[{"code":"G30","label":"Alzheimer disease","non_disease_or_special":False},{"code":"Z00","label":"General exam","non_disease_or_special":True}]}
        packets=[{"code":"G30","literal_draft":'"Alzheimer disease"[tiab]',"scope_flags":[]},{"code":"Z00","literal_draft":'"General exam"[tiab]',"scope_flags":[]}]
        features=[r for r in load_features() if r["scheme_id"] in {s["id"] for s in refs}]
        result=build(manifest,packets,{"reference_schemes":refs},features)
        self.assertEqual(result["summary"]["reference_labels"],8)
        self.assertEqual(result["summary"]["cross_scheme_comparisons"],1)
        self.assertEqual(result["summary"]["label_research_question_templates"],24)
        self.assertEqual(result["summary"]["distinct_category_discovery_queries"],1)
        self.assertEqual(result["summary"]["validated_novelty"],0)
        self.assertEqual(len({r["id"] for r in result["labels"]}),8)
        self.assertTrue(all(not r["dispatch_authorized"] for r in result["category_discovery_inventory"]))
        with self.assertRaises(ValueError):build(manifest,packets,{"reference_schemes":refs},[features[0]|{"source_pmid":"123"}])
    def test_specific_aliases_not_generic_cluster_labels(self):
        self.assertGreaterEqual(VERSION,2)
        a=extract({"title":"Rheumatoid arthritis CTAP-TB subtype"})
        self.assertTrue(any(x["scheme_id"]=="ra_ctap_2023" for x in a["named_mentions"]))
        self.assertFalse(extract({"title":"CTAP-TB in an unrelated disease"})["named_mentions"])
        self.assertFalse(any(x["scheme_id"].startswith("ad_") for x in extract({"title":"Alzheimer disease subtype 1"})["named_mentions"]))
