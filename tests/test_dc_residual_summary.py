"""Residual median statistics and unchanged native QA/update sequencing."""
from pathlib import Path
import math
import os
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import uproot

from common.lib import dc_residual_summary as summary
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calibration/scripts"))
import run_dcprm


class MedianTests(unittest.TestCase):
    def test_symmetric_histogram_is_zero(self):
        self.assertEqual(summary.binned_median([1, 1], [-.01, 0, .01]), 0.0)

    def test_interpolation_and_flow_ranks(self):
        self.assertAlmostEqual(summary.binned_median([2, 2], [0, .01, .02]), .01)
        self.assertAlmostEqual(summary.binned_median([2, 2], [0, .01, .02], 2, 0), .005)
        self.assertAlmostEqual(summary.binned_median([2, 2], [0, .01, .02], 0, 2), .015)

    def test_empty_and_outside_axis_are_not_reported_as_zero(self):
        self.assertIsNone(summary.binned_median([0, 0], [-1, 0, 1]))
        self.assertIsNone(summary.binned_median([1, 0], [-1, 0, 1], 3, 0))
        self.assertIsNone(summary.binned_median([1, 0], [-1, 0, 1], 0, 3))

    def test_invalid_histograms_are_rejected(self):
        for values, edges in [([-1, 2], [0, 1, 2]), ([1, math.nan], [0, 1, 2]),
                              ([1, 2], [0, 0, 2]), ([1], [0])]:
            with self.subTest(values=values, edges=edges):
                with self.assertRaises(ValueError):
                    summary.binned_median(values, edges)

    def test_final_check_requires_all_medians_within_five_um(self):
        rows = [{"detector": f"BLC1{side}", "plane": plane, "name": str(plane), "median_um": 0.0}
                for side in ("a", "b") for plane in range(8)]
        rows[0]["median_um"] = 5.0
        rows[1]["median_um"] = -5.0
        self.assertEqual(summary.median_block_reason(rows, blc=1), "")
        rows[0]["median_um"] = 5.001
        self.assertIn("residual_median_outside:", summary.median_block_reason(rows, blc=1))
        rows[0]["median_um"] = None
        self.assertIn("residual_median_unavailable:", summary.median_block_reason(rows, blc=1))
        self.assertIn("residual_median_unavailable:", summary.median_block_reason(rows[:-1], blc=1))

    def test_median_boundary_roundoff_is_not_a_false_failure(self):
        self.assertFalse(summary.outside_tolerance(5.0 + 1.e-12))
        self.assertTrue(summary.outside_tolerance(5.001))

    def test_threshold_is_five_micrometres(self):
        self.assertEqual(summary.MEDIAN_TOLERANCE_UM, 5.0)


class NativeQaSequenceTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)
        config = run_dcprm.config
        template_source = Path(config.PARAM_DIR) / "DCGEO/example/DCGeomParam_e72_example"
        parameter_dir = self.root / "params"
        self._patch("run_dcprm.config.PARAM_DIR", new=parameter_dir)
        self._patch("run_dcprm.config.SUB_DIR", new="e72")
        template = parameter_dir / "DCGEO/example/DCGeomParam_e72_example"
        template.parent.mkdir(parents=True, exist_ok=True)
        template.write_bytes(template_source.read_bytes())
        geometry = parameter_dir / "DCGEO/e72/DCGeomParam_run00001_K"
        geometry.parent.mkdir(parents=True, exist_ok=True)
        geometry.write_bytes(template_source.read_bytes())
        self._patch("common.lib.dcgeo_calibration_lock.config.OUTPUT_DIR", new=self.root / "results")
        self.args = SimpleNamespace(kaon=True, bcin=True, force=False, debug=False)
        self.decode_root = self.root / "decode.root"
        self.write_decode_root("bcin")
        self.order = []
        qa_session = {"input_token": run_dcprm.qa_session.input_token(self.decode_root), "meta": {}}
        for target, options in [
            ("run_dcprm.runner.require_bins", {"return_value": (self.root/"fit",)}),
            ("run_dcprm.runner.input_root", {"return_value": self.decode_root}),
            ("run_dcprm._dc_session", {"return_value": qa_session}),
            ("run_dcprm.runner.step", {}),
            ("run_dcprm.runner.warn", {}),
            ("run_dcprm.dc_qa_slack.source_paths", {"return_value": [self.root/"native.pdf"]}),
            ("common.lib.calib_anomaly.remember_check_reason", {}),
        ]:
            item = patch(target, **options);item.start();self.addCleanup(item.stop)
        self.native = self._patch("run_dcprm.runner.sh", side_effect=self._native)
        self.prepend = self._patch("common.lib.dc_residual_summary.prepend_summary",
                                   side_effect=self._prepend)
        self.update = self._patch("run_dcprm.runner.update_param", side_effect=self._update)
        self.deliver = self._patch("run_dcprm.after_qa_slack", side_effect=self._deliver)

    def write_decode_root(self, chamber):
        with uproot.recreate(self.decode_root) as output:
            tree = output.mktree(chamber, {"run_number": "uint32"})
            tree.extend({"run_number": np.asarray([1], dtype=np.uint32)})

    def _patch(self, target, **options):
        item = patch(target, **options);result = item.start()
        self.addCleanup(item.stop);return result

    def _native(self, *args, **kwargs):
        self.order.append("native")
        blc = 1 if self.args.bcin else 2
        fit_root = run_dcprm.residual_fit_root(1, blc, "K")
        fit_root.parent.mkdir(parents=True, exist_ok=True)
        with uproot.recreate(fit_root) as output:
            tree = output.mktree("tree", {
                "ch": "int32",
                "residual_p0_val": "2 * float64",
                "residual_p0_err": "2 * float64",
                "residual_p1_val": "2 * float64",
                "residual_fit_status": "2 * int32",
            })
            tree.extend({
                "ch": np.arange(8, dtype=np.int32),
                "residual_p0_val": np.zeros((8, 2), dtype=np.float64),
                "residual_p0_err": np.full((8, 2), 0.0001, dtype=np.float64),
                "residual_p1_val": np.full((8, 2), 0.18, dtype=np.float64),
                "residual_fit_status": np.zeros((8, 2), dtype=np.int32),
            })
        mtime_ns = self.decode_root.stat().st_mtime_ns + 1_000_000
        os.utime(fit_root, ns=(mtime_ns, mtime_ns))
        return 0, ""

    def _prepend(self, *args, **kwargs):
        self.order.append("overview");return {"median_tolerance_um": 5.0, "gaussian": {}, "median_guard_reason": ""}

    def _update(self, *args, **kwargs):
        self.order.append("update");return 0

    def _deliver(self, run, mode, args, rc, session=None):
        self.order.append("deliver");return rc

    def test_overview_precedes_update_and_delivery(self):
        self.assertEqual(run_dcprm.do_resi(1, "K", self.args), 0)
        self.assertEqual(self.order, ["native", "overview", "update", "deliver"])
        self.prepend.assert_called_once_with(
            self.root/"decode.root",
            self.root/"results"/"root"/"run00001"/"run00001_BLC1_residual_K.root",
            self.root/"native.pdf",
            run=1, blc=1, particle="K",
            expected_input_token=run_dcprm.qa_session.input_token(self.decode_root),
        )

    def test_bcout_uses_blc2_without_changing_fit_call(self):
        self.args.bcin = False
        self.write_decode_root("bcout")
        self.assertEqual(run_dcprm.do_resi(1, "K", self.args), 0)
        self.assertEqual(self.prepend.call_args.kwargs["blc"], 2)
        self.assertIn(" K", self.native.call_args.args[0])

    def test_overview_failure_preserves_available_qa_and_blocks_param_write(self):
        self.prepend.side_effect = RuntimeError("overview failed")
        self.assertEqual(run_dcprm.do_resi(1, "K", self.args), 3)
        self.update.assert_not_called()
        self.assertEqual(self.order, ["native", "deliver"])

    def test_old_native_pdf_is_not_made_fresh_by_prepending_an_overview(self):
        run_dcprm._dc_session.return_value = {"before": {"native.pdf": "old-digest"}}
        with patch.object(run_dcprm.qa_session, "file_sha256", return_value="old-digest"):
            self.assertEqual(run_dcprm.do_resi(1, "K", self.args), 3)
        self.prepend.assert_not_called()
        self.update.assert_not_called()
        self.assertEqual(self.order, ["native", "deliver"])

    def test_other_modes_keep_native_sequence(self):
        self.assertEqual(run_dcprm.fit_and_update(
            1, "K", self.args, "BLC_pull", "resolution", "reso"), 0)
        self.prepend.assert_not_called()
        self.assertEqual(self.order, ["native", "update", "deliver"])


if __name__ == "__main__":
    unittest.main()
