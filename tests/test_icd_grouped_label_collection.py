import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import icd_grouped_label_collection as glc
import icd_scope

MANIFEST = json.loads(Path("migration/evidence/48265583773/full-icd-manifest/manifest.json").read_text(encoding="utf-8"))


class Plan(unittest.TestCase):
    def setUp(self):
        self.tasks, self.held = glc.make_plan(MANIFEST)

    def test_one_query_per_resolved_code_and_period(self):
        self.assertEqual(len({t["code"] for t in self.tasks}), 34)
        self.assertEqual(len(self.tasks), 34 * len(glc.BASE))
        self.assertEqual(len({t["query"] for t in self.tasks}), len(self.tasks))

    def test_held_codes_carry_a_reason(self):
        self.assertEqual(len(self.held), 9)
        self.assertEqual({h["code"] for h in self.held}, set(icd_scope.ADMINISTRATIVE_HELD))
        self.assertTrue(all(h["reason"] for h in self.held))

    def test_query_covers_every_term_of_the_code(self):
        task = next(t for t in self.tasks if t["code"] == "A30" and t["metric"] == "total")
        self.assertIn('"Leprosy"[tiab] OR "Hansen disease"[tiab]', task["query"])
        self.assertIn("Date - Publication", task["query"])

    def test_no_task_carries_group_characters(self):
        for task in self.tasks:
            for term in task["terms"]:
                self.assertNotRegex(term, r"[\[\]()]")

    def test_unsafe_term_is_refused(self):
        with self.assertRaises(ValueError):
            glc.phrase('Leprosy" OR "anything')


class Run(unittest.TestCase):
    def test_dry_run_writes_plan_and_summary_without_requests(self):
        with TemporaryDirectory() as tmp:
            summary = glc.run(Path(tmp), live=False)
            self.assertEqual(summary["stop"], "dry_run")
            self.assertEqual(summary["planned"], 136)
            self.assertEqual(summary["live_requests"], 0)
            self.assertEqual(json.loads((Path(tmp) / "summary.json").read_text())["codes_held"], 9)
            self.assertEqual((Path(tmp) / "results.jsonl").read_text(), "")

    def test_live_run_records_counts(self):
        calls = []

        def fetch(query):
            calls.append(query)
            return {"status": "ok", "count": 7}

        with TemporaryDirectory() as tmp:
            summary = glc.run(Path(tmp), live=True, fetch=fetch, in_window=lambda: True)
        self.assertEqual(summary["stop"], "complete")
        self.assertEqual(len(calls), 136)
        self.assertEqual(summary["clean"], 136)
        self.assertEqual(summary["counts"]["A30"]["total"], 7)

    def test_outside_window_stops_before_any_request(self):
        with TemporaryDirectory() as tmp:
            summary = glc.run(Path(tmp), live=True, fetch=lambda q: {"status": "ok", "count": 1},
                              in_window=lambda: False)
        self.assertEqual(summary["stop"], "outside_ncbi_window")
        self.assertEqual(summary["returned"], 0)

    def test_source_stop_ends_the_run(self):
        with TemporaryDirectory() as tmp:
            summary = glc.run(Path(tmp), live=True, fetch=lambda q: {"status": "source_stop"},
                              in_window=lambda: True)
        self.assertEqual(summary["stop"], "source_stop")
        self.assertEqual(summary["returned"], 1)
        self.assertIsNone(summary["counts"]["A30"]["total"])


if __name__ == "__main__":
    unittest.main()
