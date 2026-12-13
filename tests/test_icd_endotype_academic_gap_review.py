import unittest
from icd_endotype_academic_gap_review import alias_index,audit_papers,key,POLICY
from icd_clinical_pipeline import load
from icd_molecular_subtype import references

class EndotypeAuditTests(unittest.TestCase):
    def test_aliases_exact_not_substring(self):
        rules=[{"code":"F90","aliases":["attention-deficit/hyperactivity disorder"]}]
        idx=alias_index(rules)
        self.assertEqual(idx[key("Attention deficit hyperactivity disorder")],{"F90"})
        self.assertNotIn(key("hyperkinetic movement disorder"),idx)
    def test_scope_hold_is_not_validated_claim(self):
        row={"code":"F90","academic_source_candidate_pmids":["1","2"]}
        papers={i:{"title":i,"source":"https://pubmed.ncbi.nlm.nih.gov/"+i} for i in ("1","2")}
        a=audit_papers(row,{"hold_pmids":["1"]},papers)
        self.assertEqual(a[0]["review_status"],"title_scope_hold")
        self.assertEqual(a[1]["review_status"],"source_scope_not_yet_validated")
        self.assertTrue(all(not r["scope_validated"] for r in a))
        with self.assertRaises(ValueError):audit_papers(row,{"hold_pmids":["3"]},papers)
    def test_source_specific_axes(self):
        rows={r["id"]:r for r in references()}
        p=load(POLICY)
        self.assertEqual(len(p["rules"]),len({r["code"] for r in p["rules"]}))
        self.assertTrue(set(p["added_scheme_ids"])<=set(rows))
        self.assertNotEqual(rows["pdac_tumor_expression_2015"]["labels"],rows["pdac_stroma_expression_2015"]["labels"])
        self.assertEqual(rows["sjd_blood_four_2021"]["child_code"],"M35.0")
        self.assertNotIn("aliases",rows["sjd_blood_four_2021"])
        self.assertTrue(all(not rows[i]["clinical_assignment_validated"] for i in p["added_scheme_ids"]))
        self.assertTrue(all(not a["novelty_validated"] and not a["research_ready"] for a in p["appraisals"]))

if __name__=="__main__":unittest.main()
