"""D5 writes must respect own holds and DC flags without consuming Hodo reviews."""
import importlib.util
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "calibration/scripts"
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(SCRIPTS))
from common.lib import calib_approval, channel_flags, config

spec = importlib.util.spec_from_file_location("run_d5_review_scope_under_test", SCRIPTS / "run_d5.py")
run_d5 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(run_d5)

class D5WriteReviewScopeTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.addCleanup(mock.patch.stopall)
        mock.patch.object(config, "OUTPUT_DIR", self.root).start()
        mock.patch.dict(os.environ, {"E72_CALIB_LANE": "d5"}).start()
        self.parent = self.root / "calib/run00001"
        self.parent.mkdir(parents=True)
        self.state_path = self.parent / "calib_dispatch_state.json"
        self.state_path.write_text(json.dumps({"status": "running"}))
        self.lane_path = self.parent / "lanes/d5/calib_dispatch_state.json"
        self.lane_path.parent.mkdir(parents=True)
        self.lane_path.write_text(json.dumps({"status": "running"}))
        self.geo = self.root / "DCGeomParam_run00001_K"
        template = config.PARAM_DIR / "DCGEO/example/DCGeomParam_e72_example"
        self.geo.write_bytes(template.read_bytes())
        mock.patch.object(run_d5, "dcgeo_path", return_value=self.geo).start()
        mock.patch.object(run_d5, "require_standard_d5_geometry", return_value=None).start()
        mock.patch.object(run_d5.qa_session, "input_token", return_value="fixture-token").start()
        self.backup = mock.patch.object(run_d5.runner, "backup_file").start()
        self.command = mock.patch.object(run_d5.runner, "sh", return_value=(0, "fixture applied")).start()
        self.reason = mock.patch.object(run_d5.calib_anomaly, "remember_check_reason").start()
        self.row = {"s": .01, "dy_a": -.02, "dy_b": -.03, "dy_err": .001, "dy_err_a": .001, "dy_err_b": .001}

    def flag(self, mode="hdphc", det="BHT", family="hodo"):
        channel_flags.append_flag(1, family=family, mode=mode, det=det,
                                  channel=mode + ":" + det + ":0", source="auto")

    def test_hodo_reviews_do_not_block_d5_or_clear_flags(self):
        for mode in ("hdprm", "tof", "hdphc"):
            self.flag(mode)
        before = channel_flags.read_all(1)
        self.assertTrue(run_d5.write_ofs(1, self.row, "K"))
        self.assertEqual(channel_flags.read_all(1), before)
        self.command.assert_called_once()
        self.backup.assert_called_once()

    def test_default_legacy_guard_still_blocks_hodo_review(self):
        self.flag()
        self.assertTrue(calib_approval.write_blocked(1)[0])

    def test_dc_review_still_blocks_d5_even_with_hodo_family_label(self):
        self.flag("dctdc", "BLC1", "hodo")
        self.assertFalse(run_d5.write_ofs(1, self.row, "K"))
        self.command.assert_not_called()

    def test_unknown_review_mode_is_not_ignored(self):
        self.flag("future_review_mode")
        self.assertFalse(run_d5.write_ofs(1, self.row, "K"))
        self.command.assert_not_called()

    def test_run_hold_is_preserved(self):
        self.state_path.write_text(json.dumps({"status": "held"}))
        self.assertFalse(run_d5.write_ofs(1, self.row, "K"))
        self.command.assert_not_called()

    def test_run_hold_request_is_preserved(self):
        self.state_path.write_text(json.dumps({"status": "running", "hold_requested": True}))
        self.assertFalse(run_d5.write_ofs(1, self.row, "K"))
        self.command.assert_not_called()

    def test_own_d5_lane_hold_is_preserved(self):
        self.lane_path.write_text(json.dumps({"status": "held"}))
        self.assertFalse(run_d5.write_ofs(1, self.row, "K"))
        self.command.assert_not_called()

    def test_own_d5_lane_hold_request_is_preserved(self):
        self.lane_path.write_text(json.dumps({"status": "running", "hold_requested": True}))
        self.assertFalse(run_d5.write_ofs(1, self.row, "K"))
        self.command.assert_not_called()

    def test_standalone_position_write_still_respects_d5_lane_hold(self):
        os.environ.pop("E72_CALIB_LANE", None)
        self.lane_path.write_text(json.dumps({"status": "held"}))
        self.assertFalse(run_d5.write_ofs(1, self.row, "K"))
        self.command.assert_not_called()

    def test_unrelated_hodo_lane_hold_does_not_block_running_d5(self):
        other = self.parent / "lanes/hodo/calib_dispatch_state.json"
        other.parent.mkdir(parents=True)
        other.write_text(json.dumps({"status": "held"}))
        self.assertTrue(run_d5.write_ofs(1, self.row, "K"))

    def assert_geometry_blocked(self, sequence):
        self.geometry_sequence = sequence
        code, writes, journal = self.position_pass()
        self.assertEqual(code, run_d5.runner.EXIT_CHECK)
        writes.assert_not_called()
        journal.assert_not_called()
        self.assertIn("DCGEO changed", self.reason.call_args.args[1])

    def test_geometry_changed_during_measurement(self):
        self.assert_geometry_blocked(["initial", "changed"])

    def test_geometry_changed_after_judgment_before_pending(self):
        self.assert_geometry_blocked(["initial", "initial", "changed"])

    def position_pass(self):
        row = dict(self.row, score=2.0, hist_path=self.root / "journal.txt",
                   apply_key="fixture", details_extra="fixture", state=run_d5.conv.WRITTEN)
        mock.patch.object(run_d5, "check_pos_inputs").start()
        mock.patch.object(run_d5, "d5_root", return_value=self.root / "D5.root").start()
        mock.patch.object(run_d5.qa_session, "begin", return_value={"exec_id": "fixture"}).start()
        mock.patch.object(run_d5.qa_session, "attach_params").start()
        mock.patch.object(run_d5, "measure", return_value=row).start()
        mock.patch.object(run_d5, "after_qa_slack", return_value=True).start()
        mock.patch.object(run_d5, "layer_qa", return_value=True).start()
        mock.patch.object(run_d5, "judge_pos", return_value=run_d5.conv.WRITTEN).start()
        mock.patch.object(run_d5, "write_summary").start()
        mock.patch.object(run_d5.conv, "file_sha256", return_value="fixture-sha",
                          side_effect=getattr(self, "geometry_sequence", None)).start()
        writes = mock.patch.object(run_d5, "write_ofs", return_value=True).start()
        journal = mock.patch.object(run_d5.conv, "record").start()
        args = SimpleNamespace(runs=[1], tol=.01, debug=False, force=False)
        with self.assertRaises(SystemExit) as raised:
            run_d5.do_pos(args, "K")
        return raised.exception.code, writes, journal

    def test_position_pass_ignores_hodo_review_before_pending(self):
        self.flag()
        code, writes, journal = self.position_pass()
        self.assertEqual(code, run_d5.runner.EXIT_NOT_CONVERGED)
        writes.assert_called_once()
        self.assertEqual(journal.call_count, 2)
        self.reason.assert_not_called()

    def test_position_pass_rejects_dc_review_before_pending_and_reports_reason(self):
        self.flag("dctdc", "BLC1", "dc")
        code, writes, journal = self.position_pass()
        self.assertEqual(code, run_d5.runner.EXIT_CHECK)
        writes.assert_not_called()
        journal.assert_not_called()
        self.reason.assert_called_once()
        self.assertIn("write_blocked:d5_pos", self.reason.call_args.args[1])

if __name__ == "__main__":
    unittest.main()
