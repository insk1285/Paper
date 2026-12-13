import json
import tempfile
import unittest
from pathlib import Path
from icd_clinical_pipeline import MANIFEST, load, write
from icd_clinical_literature_join import build, validate_reviews, assess_trial

def trial():
    return {"nct_id":"NCT12345678","source_url":"https://clinicaltrials.gov/study/NCT12345678",
        "conditions":["test indication"],"icd_mapping_candidates":[{"code":"M32","validated":False}],
        "context_cues":[{"cue":"biomarker_selection","field":"eligibility_exclusion"}],
        "phases":["PHASE2"],"status":"RECRUITING","lead_sponsor":{"name":"Example","class":"INDUSTRY"},
        "reported_industry_roles":[{"name":"Example","role":"lead_sponsor"}],
        "status_dates":{"startDateStruct":{"date":"2024-01-01"}},"interventions":[],
        "eligibility_criteria":"Exclusion criteria","results_posted":False,"gap_questions":[],
        "therapeutic_intervention_leads":[{"name":"Asset A","experimental_arm_link":True},{"name":"Comparator","experimental_arm_link":False}]}

class JoinTests(unittest.TestCase):
    def test_review_chronology(self):
        r={"nct_id":"NCT12345678","trial_start":"2024-01-01","novelty_validated":False,
            "causal_attribution_validated":False,"sources":[{"url":"https://example.org","date":"2024-02-01","temporal_role":"pre_start"}]}
        with self.assertRaises(ValueError):validate_reviews([r])
    def test_trial_no_false_biomarker(self):
        r=assess_trial(trial(),None)
        self.assertNotIn("positive_eligibility_and_predictive_vs_prognostic",r["review_requirements"])
        self.assertFalse(r["research_ready"])
    def test_join_partial_scope_and_assets(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d); c=p/"clinical"/"active"; l=p/"lit"; q=l/"qualitative"; out=p/"out"
            c.mkdir(parents=True); q.mkdir(parents=True)
            m=load(MANIFEST)["rows"]
            write(l/"summary.json",{"source_run":1,"unique_pmids":42})
            write(q/"summary.json",{"source_run":1})
            write(q/"category_knowledge_assessments.json",[{"code":x["code"],"label":x["label"],"context_sha256":"test","domain_assessments":{}} for x in m])
            write(q/"candidate_evidence_assessments.json",[{"code":"M32","research_type":"test","research_ready":False}])
            write(c/"summary.json",{"group":"active","complete_census":False,"unique_trials":1,"registry_reported_total":100,"icd_categories":len(m),"version_start":{},"version_end":{}})
            (c/"trials.jsonl").write_text(json.dumps(trial())+"\n",encoding="utf-8")
            with self.assertRaises(ValueError):build(p/"clinical",l,out)
            r=build(p/"clinical",l,out,True)
            self.assertEqual(r["icd_categories"],2090)
            self.assertEqual(r["experimental_asset_raw_names"],1)
            self.assertEqual(r["candidates_with_same_code_clinical_context"],1)
            self.assertFalse(r["clinical_complete_census"])
            self.assertEqual(r["validated_novelty"],0)
            (c/"trials.jsonl").write_text((json.dumps(trial())+"\n")*2,encoding="utf-8")
            with self.assertRaises(ValueError):build(p/"clinical",l,out,True)

if __name__=="__main__":unittest.main()
