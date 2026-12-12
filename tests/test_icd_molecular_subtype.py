import unittest
from icd_molecular_subtype import extract,registry,complete,references,AXES
from icd_abstract_backfill import apply_record,eligible_backfill,progress

class Subtypes(unittest.TestCase):
    def test_axes_are_typing_comentions_not_claims(self):
        a=extract({"title":"Transcriptomic study of asthma","abstract_sections":[{"label":"RESULTS","text":"Gene expression was measured."}]})
        self.assertFalse(a["typing_sections"])
        b=extract({"title":"Transcriptomic endotypes of asthma","abstract_sections":[{"label":"RESULTS","text":"Asthma type 2-high and type 2-low endotypes were examined using transcriptomics."}]})
        self.assertTrue(b["typing_sections"])
        self.assertEqual(b["named_mentions"][0]["scheme_id"],"asthma_type2_endotype")
        self.assertFalse(b["validated_subtype_assignment"])
    def test_scope_separation_and_all_codes(self):
        manifest={"rows":[{"code":c,"label":c,"chapter":"X","non_disease_or_special":c=="Z00"} for c in ("J45","J46","Z00","C50")]}
        seed=[r for r in references() if r["id"]=="asthma_type2_endotype"]
        p={"title":"Asthma type 2-high molecular endotypes","abstract_available":True}
        index={"1":{"links":[{"code":"J45"},{"code":"J46"},{"code":"Z00"}]}}
        out=registry(manifest,index,{"1":p},schemes=seed)
        self.assertEqual(out["summary"]["axis_slots"],4*len(AXES))
        self.assertEqual(out["summary"]["codes_with_reference_schemes"],1)
        self.assertEqual(out["summary"]["paper_named_scheme_links"],1)
        self.assertEqual(out["paper_evidence"][0]["named_mentions"][0]["code"],"J45")
        self.assertTrue(all(r["status"]=="special_scope_requires_underlying_disease" for r in out["axis_evidence"] if r["code"]=="Z00"))
        self.assertEqual(out["summary"]["abstracts_pending_subtype_extraction"],1)
    def test_local_cluster_not_global(self):
        a=extract({"title":"Transcriptomic molecular subtypes, cluster 1 and cluster 2"})
        self.assertTrue(a["study_local_cluster_labels"])
        self.assertTrue(all(r["scope"]=="study_local_only" for r in a["study_local_cluster_labels"]))
        self.assertFalse(a["named_mentions"])
    def test_backfill_preserves_existing_structure(self):
        old={"pmid":"1","title":"old","abstract_available":True,"abstract_sha256":"x",
             "research_structure":{"status":"section_cues_extracted","design_cues":["cohort"]}}
        new=old|{"title":"new","research_structure":{"status":"section_cues_extracted","design_cues":["trial"],
             "molecular_subtyping":{"version":2,"status":"abstract_cues_extracted"}}}
        rs={"1":old};holds={}
        self.assertEqual(eligible_backfill(rs,holds),{"1"})
        apply_record(rs,holds,new)
        self.assertTrue(complete(rs["1"]))
        self.assertEqual(rs["1"]["title"],"old")
        self.assertEqual(rs["1"]["research_structure"]["design_cues"],["cohort"])
        self.assertEqual(progress(rs,holds)["subtype_abstract_backfill_pending"],0)
    def test_unmatched_disease_no_named_assignment(self):
        a=extract({"title":"Breast cancer basal-like expression subtype"})
        self.assertEqual(a["named_mentions"][0]["scheme_id"],"breast_intrinsic_expression")
        a=extract({"title":"Basal-like subtype in an unrelated disease"})
        self.assertFalse(a["named_mentions"])
