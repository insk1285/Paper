import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from icd_level1_learning_routes import canonical_sha
from icd_level1_learning_routes import route,CRITERIA

class LearningRoutesTest(unittest.TestCase):
    def context(self):
        domains={k:{"source_review_candidate_pmids":[]} for k in ("pathogenesis","molecular_network","molecular_subtype","cross_disease_relationship","unresolved_questions","research_opportunity")}
        return {"code":"A00","label":"Cholera","domain_assessments":domains},{"clinical_trial_counts":{}}
    def test_missing_is_not_absence_or_completion(self):
        k,a=self.context();r=route(k,a,[],[],None,0)
        self.assertEqual(len(r["criteria"]),8)
        self.assertEqual(r["next_route"],"retrieve_and_scope_academic_sources")
        self.assertFalse(r["parent_disease_learning_complete"])
        self.assertFalse(r["validated_novelty"])
    def test_scoped_exit_not_parent_completion(self):
        k,a=self.context();n={"id":"scope","scope":"specific phenotype","disposition":"move_on_existing_overlap","criteria":{c:{"state":"followup_required","finding":"Further review"} for c in CRITERIA}}
        r=route(k,a,[],[],n,0)
        self.assertEqual(r["next_route"],"move_on_existing_overlap")
        self.assertFalse(r["parent_disease_learning_complete"])
        self.assertEqual(r["criteria"]["pathogenesis"]["scope"],"specific phenotype")

    def test_inherited_route_separate_from_fresh(self):
        k,a=self.context()
        n={"id":"old","scope":"narrow","review_provenance":"inherited_prior_dossier","disposition":"move_on_missing_evidence","criteria":{c:{"state":"inherited_scoped_review","finding":"Prior source"} for c in CRITERIA}}
        r=route(k,a,[],["old_dossier"],n,0)
        self.assertIsNone(r["current_scoped_review_id"])
        self.assertEqual(r["inherited_exit_record_id"],"old")
        self.assertFalse(r["parent_disease_learning_complete"])
    def test_canonical_source_hash_ignores_formatting(self):
        with TemporaryDirectory() as tmp:
            a=Path(tmp)/"a.json";b=Path(tmp)/"b.json"
            a.write_bytes(b'{ "a": 1, "b": 2 }\r\n')
            b.write_bytes(b'{\n"b":2,"a":1\n}\n')
            self.assertEqual(canonical_sha(a),canonical_sha(b))
            b.write_bytes(b'{"a":2,"b":2}')
            self.assertNotEqual(canonical_sha(a),canonical_sha(b))

if __name__=="__main__":unittest.main()
