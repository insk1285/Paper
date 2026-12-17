import json
import tempfile
import unittest
from pathlib import Path
import icd_scope_v2_collection as c


class ScopeV2CollectionTests(unittest.TestCase):
    def test_plan_is_fixed_and_separate(self):
        tasks = c.make_plan(json.loads(c.MANIFEST.read_text(encoding="utf-8")))
        self.assertEqual(len(tasks), 16)
        self.assertEqual({t["code"] for t in tasks}, {"U04", "U07", "U09", "U10"})
        u07 = [t for t in tasks if t["code"] == "U07" and t["metric"] == "total"][0]
        self.assertEqual(u07["query"], '("COVID-19"[tiab]) AND ("1800/01/01"[Date - Publication] : "2026/12/09"[Date - Publication])')
        self.assertTrue(all("[" not in t["search_label"] for t in tasks))

    def test_dry_run_makes_no_requests(self):
        with tempfile.TemporaryDirectory() as d:
            s = c.run(Path(d), live=False)
        self.assertEqual((s["stop"], s["live_requests"], s["returned"]), ("dry_run", 0, 0))

    def test_source_stop_ends_run(self):
        calls = []
        def fetch(q):
            calls.append(q)
            return {"status": "ok", "count": 5} if len(calls) < 3 else {"status": "source_stop", "count": None}
        with tempfile.TemporaryDirectory() as d:
            s = c.run(Path(d), live=True, fetch=fetch, in_window=lambda: True)
        self.assertEqual((s["stop"], s["returned"], s["clean"]), ("source_stop", 3, 2))

    def test_window_closed_makes_no_requests(self):
        with tempfile.TemporaryDirectory() as d:
            s = c.run(Path(d), live=True, fetch=lambda q: self.fail("request outside window"), in_window=lambda: False)
        self.assertEqual((s["stop"], s["returned"]), ("outside_ncbi_window", 0))


if __name__ == "__main__":
    unittest.main()
