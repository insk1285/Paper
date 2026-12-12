import unittest
from icd_whole_scope_atlas import phenotype_rows,special_queries,classify
from icd_mesh_candidates import normalize
from icd_paper_corpus import hash_text
class WholeScopeAtlasTests(unittest.TestCase):
    def test_excluded_and_child_scope_not_parent(self):
        c={"mesh_id":"D1","concept_id":"M1","trees":["C10"],"mesh_label":"Test syndrome"}
        idx={normalize("Test syndrome"):{("D1","M1")}}
        w={"code":"A00","label":"Parent disease","non_disease_or_special":False,
           "rubrics":[{"kind":"exclusion","text":"Test syndrome","references":[]}],
           "immediate_subcategories":[{"code":"A00.1","label":"Test syndrome"}]}
        rows=phenotype_rows(w,idx,{("D1","M1"):c},"2026-12-09")
        self.assertEqual(len(rows),2)
        self.assertTrue(all(r["query"] is None for r in rows))
        w["rubrics"]=[]
        row=phenotype_rows(w,idx,{("D1","M1"):c},"2026-12-09")[0]
        self.assertEqual(row["child_code"],"A00.1")
        self.assertEqual(row["parent_code"],"A00")
        self.assertIn('"Test syndrome"[tiab]',row["query"])
        self.assertNotIn("Parent disease",row["query"])
        self.assertFalse(row["parent_equivalence_validated"])
    def test_special_tracks_do_not_get_disease_omics_queries(self):
        rows=special_queries("Z00","health_status_services",'"General examination"[tiab]',"2026-12-09")
        self.assertEqual(len(rows),7)
        self.assertEqual(sum(r["metrics"][0].startswith("special:") for r in rows),3)
        self.assertTrue(all("tech_" not in r["metrics"][0] for r in rows))
    def test_exact_same_scope_only(self):
        q='"Disease"[tiab]';h=hash_text(q)
        row={"code":"A00","query":q,"query_sha256":h}
        result=classify(row,set(),{}, {("A01",q):[{"clean":True,"count":5}]},set(),{h})
        self.assertIsNone(result["count"])
        self.assertEqual(result["evidence_status"],"same_query_other_scope_review")
        result=classify(row,set(),{}, {("A00",q):[{"clean":True,"count":5}]},set(),{h})
        self.assertEqual(result["count"],5)
