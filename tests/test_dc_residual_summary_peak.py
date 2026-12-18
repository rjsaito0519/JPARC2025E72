"""The residual overview reads only current, valid native Gaussian peak fits."""
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
import uproot

from common.lib import config, dc_residual_summary, qa_session


class GaussianResidualOverviewTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.input = self.base / "run02652_BcIn.root"
        fit_dir = self.base / "run02652"
        fit_dir.mkdir()
        self.fit = fit_dir / "run02652_BLC1_residual_K.root"
        self.means = np.arange(16, dtype=np.float64).reshape(8, 2) / 10000.0
        self.widths = np.full((8, 2), 0.18, dtype=np.float64)
        self.statuses = np.zeros((8, 2), dtype=np.int32)
        self.write_input()
        self.write_fit()
        os.utime(self.fit, ns=(self.input.stat().st_mtime_ns + 1_000_000,
                               self.input.stat().st_mtime_ns + 1_000_000))

    def write_input(self):
        with uproot.recreate(self.input) as output:
            output.mktree("bcin", {"run_number": "int32"})
            output["bcin"].extend({"run_number": np.array([2652], dtype=np.int32)})
            for side in ("a", "b"):
                for plane in range(8):
                    output[f"BLC1{side}_Track_Residual_plane{plane}_K"] = (
                        np.ones(80, dtype=np.float64), np.linspace(-2.0, 2.0, 81),
                    )

    def write_fit(self, *, include_status=True):
        branches = {"residual_p0_val": "2 * float64",
                    "residual_p0_err": "2 * float64",
                    "residual_p1_val": "2 * float64"}
        values = {"residual_p0_val": self.means,
                  "residual_p0_err": np.full((8, 2), 0.00002, dtype=np.float64),
                  "residual_p1_val": self.widths}
        if include_status:
            branches["residual_fit_status"] = "2 * int32"
            values["residual_fit_status"] = self.statuses
        with uproot.recreate(self.fit) as output:
            output.mktree("tree", branches)
            output["tree"].extend(values)

    def read(self):
        return dc_residual_summary.read_gaussian_centers(
            self.fit, self.input, run=2652, blc=1, particle="K",
            expected_input_token=qa_session.input_token(self.input),
        )

    def test_reads_all_native_centers_and_relative_corrections(self):
        result = self.read()
        self.assertEqual(16, len(result["records"]))
        self.assertAlmostEqual(0.0, result["records"][0]["gaussian_center_um"])
        self.assertAlmostEqual(0.2, result["records"][1]["gaussian_center_um"])
        self.assertAlmostEqual(0.1, result["records"][8]["gaussian_center_um"])
        self.assertEqual("BLC1a/U1 native Gaussian center", result["reference"])
        self.assertAlmostEqual(1.5, result["max_abs_relative_correction_um"])
        self.assertEqual("ana_helper::residual_fit; two Gaussian fits, +/-1.3 RMS then +/-1.3 fitted sigma",
                         result["fit_definition"])
        self.assertAlmostEqual(0.02, result["records"][0]["gaussian_center_error_um"])
        self.assertEqual(64, len(result["fit_root_sha256"]))

    def test_bad_status_has_no_median_fallback(self):
        self.statuses[3, 1] = 2
        self.write_fit()
        os.utime(self.fit, ns=(self.input.stat().st_mtime_ns + 1_000_000,
                               self.input.stat().st_mtime_ns + 1_000_000))
        with self.assertRaisesRegex(ValueError, "fit status is invalid"):
            self.read()

    def test_missing_native_status_is_rejected(self):
        self.write_fit(include_status=False)
        os.utime(self.fit, ns=(self.input.stat().st_mtime_ns + 1_000_000,
                               self.input.stat().st_mtime_ns + 1_000_000))
        with self.assertRaisesRegex(ValueError, "branches or eight plane rows"):
            self.read()

    def test_stale_fit_is_rejected(self):
        os.utime(self.fit, ns=(self.input.stat().st_mtime_ns - 1_000_000,
                               self.input.stat().st_mtime_ns - 1_000_000))
        with self.assertRaisesRegex(ValueError, "not newer than its residual input"):
            self.read()

    def test_fit_path_run_particle_and_chamber_must_match(self):
        wrong = self.base / "run02653" / "run02653_BLC1_residual_K.root"
        wrong.parent.mkdir()
        wrong.write_bytes(self.fit.read_bytes())
        with self.assertRaisesRegex(ValueError, "path run/particle/chamber"):
            dc_residual_summary.read_gaussian_centers(
                wrong, self.input, run=2652, blc=1, particle="K",
                expected_input_token=qa_session.input_token(self.input),
            )

    def test_input_change_during_read_is_rejected(self):
        from unittest.mock import patch
        expected = qa_session.input_token(self.input)
        with patch("common.lib.qa_session.input_token", side_effect=[
                expected, "changed-after-read"]):
            with self.assertRaisesRegex(ValueError, "changed while native fit values"):
                dc_residual_summary.read_gaussian_centers(
                    self.fit, self.input, run=2652, blc=1, particle="K",
                    expected_input_token=expected,
                )

    def test_run_identity_is_required(self):
        with uproot.recreate(self.input) as output:
            output.mktree("bcin", {"run_number": "int32"})
            output["bcin"].extend({"run_number": np.array([2653], dtype=np.int32)})
        os.utime(self.fit, ns=(self.input.stat().st_mtime_ns + 1_000_000,
                               self.input.stat().st_mtime_ns + 1_000_000))
        with self.assertRaisesRegex(ValueError, "does not match input ROOT run_number"):
            self.read()


    def test_median_guard_remains_separate_and_unchanged(self):
        records = [{"detector": f"BLC1{side}", "plane": plane,
                    "name": dc_residual_summary.PLANE_NAMES[plane], "median_um": 0.0}
                   for side in ("a", "b") for plane in range(8)]
        records[0]["median_um"] = 6.116
        self.assertTrue(dc_residual_summary.median_block_reason(records, blc=1)
                        .startswith("residual_median_outside:"))
        records[0]["median_um"] = None
        self.assertTrue(dc_residual_summary.median_block_reason(records, blc=1)
                        .startswith("residual_median_unavailable:"))


if __name__ == "__main__":
    unittest.main()
