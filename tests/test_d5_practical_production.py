import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calibration" / "scripts"))

from calibration.scripts import run_d5
from common.lib.d5_practical_alignment import POLICY


class D5PracticalProductionTests(unittest.TestCase):
    def test_history_requires_latest_method_and_matching_geometry_sha(self):
        with tempfile.TemporaryDirectory() as tmp:
            geometry = Path(tmp) / "DCGeomParam_run02295_K"
            geometry.write_text("current geometry\n")
            history = Path(tmp) / "d5_pos_K.txt"
            sha = run_d5.conv.file_sha256(geometry)
            history.write_text(
                f"date\tBLC1\t1\t{run_d5.conv.WRITTEN}\tpractical_policy={POLICY} "
                f"after={sha} measured_dy_a_mm=-0.004 measured_dy_a_err_mm=0.002 "
                "measured_dy_b_mm=0.003 measured_dy_b_err_mm=0.001 measured_s_mm=0.002\n"
            )
            with patch.object(run_d5, "pos_hist_path", return_value=history), patch.object(
                run_d5, "dcgeo_path", return_value=geometry
            ):
                self.assertEqual(run_d5.previous_practical_measurement(2295, "K"), {
                    "dy_a": -.004, "dy_a_err": .002, "dy_b": .003,
                    "dy_b_err": .001, "s": .002,
                })
                geometry.write_text("different geometry\n")
                self.assertIsNone(run_d5.previous_practical_measurement(2295, "K"))

    def test_component_damping_is_bound_to_prior_geometry_and_measurement(self):
        with tempfile.TemporaryDirectory() as tmp:
            geometry = Path(tmp) / "geometry"
            geometry.write_text("post-write geometry\n")
            history = Path(tmp) / "history"
            sha = run_d5.conv.file_sha256(geometry)
            history.write_text(
                f"date\tBLC1\t2\t{run_d5.conv.WRITTEN}\tpractical_policy={POLICY} "
                f"after={sha} measured_dy_a_mm=-0.004 measured_dy_a_err_mm=0.006 "
                "measured_dy_b_mm=0.003 measured_dy_b_err_mm=0.001 measured_s_mm=0.002\n"
            )
            current = {"dy_a": .003, "dy_err_a": .006, "dy_b": .004,
                       "dy_err_b": .001, "dy_err": .006, "s": .002}
            with patch.object(run_d5, "pos_hist_path", return_value=history), patch.object(
                run_d5, "dcgeo_path", return_value=geometry
            ):
                self.assertTrue(run_d5.assess_practical_position(2295, "K", current))
            self.assertEqual(current["applied_dy_a"], .0015)
            self.assertEqual(current["applied_dy_b"], .004)
            self.assertEqual(current["applied_s"], .002)

    def test_legacy_history_is_not_used_as_a_damping_baseline(self):
        with tempfile.TemporaryDirectory() as tmp:
            geometry = Path(tmp) / "geometry"
            geometry.write_text("g")
            history = Path(tmp) / "history"
            history.write_text(f"date\tBLC1\t1\t{run_d5.conv.WRITTEN}\tapply=old after=abc\n")
            with patch.object(run_d5, "pos_hist_path", return_value=history), patch.object(
                run_d5, "dcgeo_path", return_value=geometry
            ):
                self.assertIsNone(run_d5.previous_practical_measurement(2709, "K"))

    def test_damped_effective_values_are_the_only_values_written(self):
        measured = {"dy_a": .006, "dy_b": .004, "s": -.002,
                    "applied_dy_a": .003, "applied_dy_b": .004, "applied_s": -.001}
        with patch.object(run_d5, "require_standard_d5_geometry"), patch.object(
            run_d5, "position_write_blocked", return_value=(False, "")
        ), patch.object(run_d5.runner, "backup_file"), patch.object(
            run_d5.runner, "sh", return_value=(0, "written")
        ) as shell:
            self.assertTrue(run_d5.write_ofs(2295, measured, "K"))
        command = shell.call_args.args[0]
        self.assertIn("BLC1a:-0.00100,0.00300", command)
        self.assertIn("BLC1b:0.00100,0.00400", command)

    def test_hard_ten_micrometre_position_gate_is_unchanged(self):
        measurement = {"dy_a": .010, "dy_b": -.004, "s": .002,
                       "dy_err": .001, "dy_err_a": .001, "dy_err_b": .001}
        self.assertEqual(run_d5.pos_score(measurement, .010), 1.0)


if __name__ == "__main__":
    unittest.main()
