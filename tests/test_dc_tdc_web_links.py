"""DC T0 gate links and validation use the matching persisted lane state."""
import json
import sys
import tempfile
import unittest

import awkward as ak
import numpy as np
import uproot
from pathlib import Path
from unittest import mock

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "calibration/scripts"))

from common.lib import calib_approval, config, dc_tdc_tuning, qa_session, runner
import calib_dispatch as cd
import update_dctdc


class DcTdcWebLinkTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.output = Path(self.tmp.name)
        patch = mock.patch.object(config, "OUTPUT_DIR", self.output)
        patch.start()
        self.addCleanup(patch.stop)
        data_patch = mock.patch.object(config, "DATA_DIR", self.output / "data")
        data_patch.start()
        self.addCleanup(data_patch.stop)
        self.run = 4734

    def state(self, lane="bcin", particle="kaon", *, step="dc_t0", index=0, hold_id="hold-1", include_plan=True):
        root = self.output / "calib" / f"run{self.run:05d}" / "lanes" / lane
        root.mkdir(parents=True, exist_ok=True)
        state = {
            "run": self.run, "lane": lane, "status": "held", "step": step,
            "index": index,
            "hold": {"id": hold_id, "lane": lane, "step": step, "index": index,
                     "reason": "legacy T0 fit result"},
        }
        if include_plan:
            state["plan"] = {"calib_particle": particle}
        (root / "calib_dispatch_state.json").write_text(json.dumps(state))
        return state

    def hold(self, lane="bcin", *, particle="kaon", index=0, hold_id="hold-1"):
        return {"id": hold_id, "lane": lane, "step": "dc_t0", "index": index,
                "reason": "legacy T0 fit result", "particle": particle}

    @staticmethod
    def action_ids(blocks):
        return [element.get("action_id") for block in blocks if block.get("type") == "actions"
                for element in block.get("elements", [])]

    def decode_input(self, lane="bcin"):
        tag = "BcIn" if lane == "bcin" else "BcOut"
        path = config.DATA_DIR / f"run{self.run:05d}_{tag}.root"
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.exists():
            path.write_bytes(b"decode input fixture")
        return path

    def fit_root(self, lane="bcin", suffix="K"):
        chamber = "BLC1" if lane == "bcin" else "BLC2"
        path = self.output / "root" / f"run{self.run:05d}" / f"run{self.run:05d}_{chamber}_TDC_{suffix}.root"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()
        self.decode_input(lane)
        return path

    def write_fit_tree(self, root, token, *, zero=False):
        values = [[100.0, 101.0, 102.0, 103.0] for _ in range(8)]
        if zero:
            values[1][1] = 0.0
        with uproot.recreate(root) as output:
            output.mktree("tree", {"ch": np.arange(8, dtype=np.int32),
                                    "tdc_p0_val": ak.Array(values)})
            output["dc_tdc_input_token"] = token

    def test_links_cover_both_lanes_and_particle_suffixes_on_both_gate_types(self):
        for lane, particle, suffix, detector in (
            ("bcin", "kaon", "K", "BLC1a"), ("bcout", "pion", "Pi", "BLC2a"),
        ):
            with self.subTest(lane=lane, particle=particle):
                self.state(lane, particle)
                self.fit_root(lane, suffix)
                with mock.patch("calibration.scripts.update_dctdc.make_dictdata", return_value={"ok": [1]}), \
                     mock.patch.object(dc_tdc_tuning, "unapplied_settings", return_value=False):
                    step = calib_approval.step_gate_action_blocks(
                        self.run, "dc_t0", 0, hold_id="hold-1", lane=lane,
                    )
                    exit_blocks = calib_approval.exit_check_action_blocks(
                        self.run, "dc_t0", 0, "hold-1", lane=lane,
                        reason="legacy T0 fit result",
                    )
                expected = (f"?run={self.run}&mode=dc_tdc&particle={suffix}"
                            f"&lane={lane}&detector={detector}")
                for blocks in (step, exit_blocks):
                    text = json.dumps(blocks)
                    self.assertIn(expected, text)
                    self.assertIn("http://localhost:8767/", text)
                    self.assertIn("calib_step_proceed", self.action_ids(blocks))

    def test_hodo_t0_link_is_unchanged(self):
        blocks = calib_approval.step_gate_action_blocks(self.run, "hodo_t0", 0)
        exit_blocks = calib_approval.exit_check_action_blocks(
            self.run, "hodo_t0", 0, "hodo-hold", lane="hodo", reason="hodo review",
        )
        text = json.dumps(blocks + exit_blocks)
        self.assertIn("mode=t0", text)
        self.assertNotIn("mode=dc_tdc", text)

    def test_legacy_zero_fit_blocks_slack_and_cli_continue(self):
        state = self.state("bcout", "kaon")
        root = self.fit_root("bcout", "K")
        input_path = self.decode_input("bcout")
        self.write_fit_tree(root, qa_session.input_token(input_path), zero=True)
        with mock.patch.object(dc_tdc_tuning, "unapplied_settings", return_value=False):
            with self.assertRaisesRegex(ValueError, "non-positive TDC t0"):
                update_dctdc.make_dictdata(root, input_path=input_path)
            blocked = calib_approval.continue_block_reason(self.run, self.hold("bcout"))
            self.assertIn("TDC fit ROOTを検証できません", blocked)
            step_blocks = calib_approval.step_gate_action_blocks(
                self.run, "dc_t0", 0, hold_id="hold-1", lane="bcout",
            )
            self.assertNotIn("calib_step_proceed", self.action_ids(step_blocks))
            self.assertIn("mode=dc_tdc", json.dumps(step_blocks))
            blocks = calib_approval.exit_check_action_blocks(
                self.run, "dc_t0", 0, "hold-1", lane="bcout",
                reason="legacy T0 fit result",
            )
            self.assertNotIn("calib_step_proceed", self.action_ids(blocks))
            self.assertIn("mode=dc_tdc", json.dumps(blocks))
        state_path = self.output / "calib" / f"run{self.run:05d}" / "lanes" / "bcout" / "calib_dispatch_state.json"
        cd.write_state(self.run, state, lane="bcout")
        with mock.patch.dict("os.environ", {"E72_CALIB_LANE": "bcout"}), \
             mock.patch("calibration.scripts.update_dctdc.make_dictdata",
                        side_effect=ValueError("zero T0")), \
             mock.patch.object(dc_tdc_tuning, "unapplied_settings", return_value=False):
            with self.assertRaises(SystemExit) as rejected:
                cd.apply_decide(self.run, "continue", hold_id="hold-1")
        self.assertEqual(rejected.exception.code, runner.EXIT_FAIL)
        self.assertEqual(json.loads(state_path.read_text())["status"], "held")

    def test_saved_manual_settings_not_in_current_fit_block_continue(self):
        self.state("bcin", "pion")
        self.fit_root("bcin", "Pi")
        with mock.patch("calibration.scripts.update_dctdc.make_dictdata", return_value={"ok": [1]}), \
             mock.patch.object(dc_tdc_tuning, "unapplied_settings", return_value=True):
            message = calib_approval.continue_block_reason(self.run, self.hold("bcin", particle="pion"))
        self.assertIn("未反映", message)
        self.assertIn("新しいQA", message)

    def test_corrected_fit_and_applied_settings_allow_continue(self):
        self.state("bcin", "kaon")
        self.fit_root("bcin", "K")
        with mock.patch("calibration.scripts.update_dctdc.make_dictdata", return_value={"ok": [1]}) as make_data, \
             mock.patch.object(dc_tdc_tuning, "unapplied_settings", return_value=False):
            self.assertEqual(calib_approval.continue_block_reason(self.run, self.hold("bcin")), "")
        self.assertEqual(make_data.call_args.kwargs["input_path"], self.decode_input("bcin"))

    def test_persisted_state_without_plan_or_particle_still_validates_legacy_pi_fit(self):
        self.state("bcin", include_plan=False)
        root = self.fit_root("bcin", "Pi")
        input_path = self.decode_input("bcin")
        token = qa_session.input_token(input_path)
        with mock.patch.object(dc_tdc_tuning, "unapplied_settings", return_value=False):
            self.write_fit_tree(root, "wrong-input-token")
            mismatch = calib_approval.continue_block_reason(
                self.run, self.hold("bcin", particle=None),
            )
            self.assertIn("fit ROOTを検証できません", mismatch)
            self.write_fit_tree(root, token, zero=True)
            zero = calib_approval.continue_block_reason(
                self.run, self.hold("bcin", particle=None),
            )
            self.assertIn("fit ROOTを検証できません", zero)
            self.write_fit_tree(root, token)
            self.assertEqual(calib_approval.continue_block_reason(
                self.run, self.hold("bcin", particle=None),
            ), "")

    def test_lane_particle_and_no_state_compatibility(self):
        self.state("bcin", "pion")
        self.fit_root("bcin", "Pi")
        with mock.patch("calibration.scripts.update_dctdc.make_dictdata", return_value={"ok": [1]}), \
             mock.patch.object(dc_tdc_tuning, "unapplied_settings", return_value=False):
            message = calib_approval.continue_block_reason(
                self.run, self.hold("bcin", particle="kaon"),
            )
        self.assertIn("粒子設定が一致しません", message)
        other_run = self.run + 1
        saved_run = self.run
        self.run = other_run
        self.state("bcout", "kaon")
        self.assertIn("laneが停止情報と異なります",
                      calib_approval.continue_block_reason(self.run, self.hold("bcin")))
        missing_lane = calib_approval.continue_block_reason(
            self.run, {"step": "dc_t0", "index": 0, "id": "hold-1", "reason": "legacy T0 fit result"},
        )
        self.run = saved_run
        self.assertIn("laneを確認できません", missing_lane)

        # Synthetic/old-host calls without persisted lane state remain generic and never guess a link.
        empty = tempfile.TemporaryDirectory()
        self.addCleanup(empty.cleanup)
        with mock.patch.object(config, "OUTPUT_DIR", Path(empty.name)):
            self.assertEqual(calib_approval.continue_block_reason(self.run, self.hold("bcin")), "")
            blocks = calib_approval.step_gate_action_blocks(self.run, "dc_t0", 0, hold_id="old-host")
            self.assertNotIn("mode=dc_tdc", json.dumps(blocks))
        bad_state = self.output / "calib" / f"run{self.run:05d}" / "lanes" / "bcin" / "calib_dispatch_state.json"
        bad_state.parent.mkdir(parents=True, exist_ok=True)
        bad_state.write_text("not-json")
        guarded = calib_approval.step_gate_action_blocks(
            self.run, "dc_t0", 0, hold_id="old-host", lane="bcin",
        )
        self.assertNotIn("calib_step_proceed", self.action_ids(guarded))


if __name__ == "__main__":
    unittest.main()
