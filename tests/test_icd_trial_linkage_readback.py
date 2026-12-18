import datetime as dt
import json
import unittest

import icd_trial_linkage_readback as rb


def study(nct="NCT04578834", posted=True, primary=None, secondary=None, biospec=None, sharing=None):
    return {
        "hasResults": posted,
        "protocolSection": {
            "identificationModule": {"nctId": nct, "briefTitle": "Study of LNP023 in IgA Nephropathy"},
            "statusModule": {"overallStatus": "COMPLETED", "statusVerifiedDate": "2026-11"},
            "sponsorCollaboratorsModule": {"leadSponsor": {"name": "Novartis", "class": "INDUSTRY"}},
            "conditionsModule": {"conditions": ["IgA Nephropathy"]},
            "designModule": {"studyType": "INTERVENTIONAL", "phases": ["PHASE3"],
                             "enrollmentInfo": {"count": 517, "type": "ACTUAL"},
                             "designInfo": {"allocation": "RANDOMIZED"},
                             "bioSpec": biospec or {}},
            "outcomesModule": {"primaryOutcomes": primary if primary is not None else
                               [{"measure": "Ratio to Baseline in UPCR at 9 Months", "timeFrame": "Baseline and 9 months"}],
                               "secondaryOutcomes": secondary or []},
            "ipdSharingStatementModule": sharing or {},
        },
    }


class LoadCandidates(unittest.TestCase):
    def test_posted_rows_only_and_unique(self):
        rows = rb.load_candidates()
        self.assertEqual(len(rows), 51)
        self.assertEqual(len(rows), len({r["nct_id"] for r in rows}))
        self.assertEqual({r["context"] for r in rows}, {"N02", "Q99"})

    def test_all_rows_include_unposted(self):
        self.assertEqual(len(rb.load_candidates(posted_only=False)), 288)


class Linkage(unittest.TestCase):
    def test_results_with_specimen_cue(self):
        result = rb.linkage(study(secondary=[{"measure": "Change in urinary complement", "timeFrame": "24 months"}]))
        self.assertEqual(result["route"], "registry_results_and_specimen_cue")
        self.assertEqual(result["specimen_or_biomarker_outcome_cues"][0]["cues"], ["complement", "urinary"])
        self.assertFalse(result["per_patient_linkage_validated"])

    def test_results_without_specimen_cue(self):
        self.assertEqual(rb.linkage(study())["route"], "registry_results_only")

    def test_specimen_cue_without_results(self):
        self.assertEqual(rb.linkage(study(posted=False))["route"], "no_registry_linkage_evidence")
        result = rb.linkage(study(posted=False, primary=[{"measure": "Serum FMRP", "timeFrame": "Week 12"}]))
        self.assertEqual(result["route"], "specimen_cue_only")

    def test_time_frame_and_biospec_recorded(self):
        result = rb.linkage(study(biospec={"retention": "SAMPLES_WITH_DNA", "description": "whole blood"}))
        self.assertEqual(result["primary_outcomes_with_time_frame"], 1)
        self.assertEqual(result["biospec"]["retention"], "SAMPLES_WITH_DNA")

    def test_ipd_sharing_detail_kept(self):
        result = rb.linkage(study(sharing={"ipdSharing": "YES", "ipdSharingTimeFrame": "after study completion"}))
        self.assertEqual(result["ipd_sharing_declared"], "YES")
        self.assertEqual(result["ipd_sharing_detail"], {"ipdSharingTimeFrame": "after study completion"})


class Readback(unittest.TestCase):
    def setUp(self):
        self.candidate = {"context": "N02", "nct_id": "NCT04578834", "group": "completed", "original_codes": "-"}

    def test_record_fields(self):
        record = rb.readback(self.candidate, study(), "ab" * 32, today=dt.date(2026, 12, 18))
        self.assertEqual(record["source_url"], "https://clinicaltrials.gov/study/NCT04578834")
        self.assertEqual(record["readback_date"], "2026-12-18")
        self.assertEqual(record["sha256"], "ab" * 32)
        self.assertEqual(record["lead_sponsor"]["name"], "Novartis")
        self.assertEqual(record["enrollment"]["count"], 517)
        json.dumps(record)

    def test_identity_mismatch_rejected(self):
        with self.assertRaises(ValueError):
            rb.readback(self.candidate, study(nct="NCT00000000"), "cd" * 32)


class Summary(unittest.TestCase):
    def test_counts_by_route_and_scope(self):
        records = [
            rb.readback({"context": "N02", "nct_id": "NCT04578834", "group": "completed", "original_codes": "-"},
                        study(secondary=[{"measure": "Serum biomarker", "timeFrame": "9 months"}]), "a" * 64),
            rb.readback({"context": "Q99", "nct_id": "NCT02920892", "group": "completed", "original_codes": "-"},
                        study(nct="NCT02920892"), "b" * 64),
        ]
        summary = rb.summarize(records)
        self.assertEqual(summary["records"], 2)
        self.assertEqual(summary["routes"]["registry_results_and_specimen_cue"], 1)
        self.assertEqual(summary["routes_by_question_scope"]["Q99"], {"registry_results_only": 1})
        self.assertEqual(summary["read_first"], ["NCT04578834"])


class OfflineMain(unittest.TestCase):
    def test_offline_makes_no_request(self):
        def refuse(*args, **kwargs):
            raise AssertionError("offline mode must not open a connection")
        original = rb.urllib.request.urlopen
        rb.urllib.request.urlopen = refuse
        try:
            self.assertEqual(rb.main([]), 0)
        finally:
            rb.urllib.request.urlopen = original


if __name__ == "__main__":
    unittest.main()
