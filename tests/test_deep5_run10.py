import os, tempfile, unittest
from pathlib import Path
from unittest import mock
import deep5_run10 as R


class Run10Tests(unittest.TestCase):
    def test_step_order(self):
        self.assertEqual(R.NAMES, ["collect", "pmc", "analyze", "validate", "pmc_analyze", "shortlist", "angles",
                                   "pmc_extra", "pmc_analyze_late", "shortlist_late"])
        self.assertNotIn(R.META, [c for _, cs in R.STEPS for c in cs])
        self.assertIn(["src/deep5_angles.py", "all", "--check", "15"], dict(R.STEPS)["angles"])

    def test_run_step_logs_and_reports_failure(self):
        with tempfile.TemporaryDirectory() as d:
            ok_py, bad_py = Path(d) / "ok.py", Path(d) / "bad.py"
            ok_py.write_text("print('hello')\n"); bad_py.write_text("raise SystemExit(3)\n")
            with mock.patch.object(R, "LOG", Path(d)):
                self.assertTrue(R.run_step("t", [[str(ok_py)]]))
                self.assertIn("hello", (Path(d) / "run10_t.log").read_text(encoding="utf-8"))
                self.assertFalse(R.run_step("u", [[str(ok_py)], [str(bad_py)]]))
                self.assertTrue((Path(d) / "run10_u_1.log").exists())

    def test_alive(self):
        self.assertTrue(R.alive(os.getpid()))
        self.assertFalse(R.alive(999999))


if __name__ == "__main__":
    unittest.main()
