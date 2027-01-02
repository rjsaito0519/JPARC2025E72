"""Invalid TDC fits must reach CHECK without touching any parameter target."""
import contextlib
import copy
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest import mock

import awkward as ak
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "calibration/scripts"), str(REPO)]
import update_dctdc
import update_param
import run_dcprm
from common.lib import config, qa_session


def candidate_values(count=4):
    values = (ak.unflatten(np.array([], dtype=np.float64), np.zeros(8, dtype=np.int64))
              if count == 0 else ak.Array([[100. + plane + side for side in range(count)] for plane in range(8)]))
    return {"ch": np.arange(8, dtype=np.int32), "tdc_p0_val": values}


def fit_metadata():
    return {"tdc_fit_valid": ak.Array([[1] * 4 for _ in range(8)]),
            "tdc_fit_status": ak.Array([[0] * 4 for _ in range(8)]),
            "tdc_fit_covariance": ak.Array([[3] * 4 for _ in range(8)]),
            "tdc_fit_method": ak.Array([["erfc_fixed_amplitude"] * 4 for _ in range(8)])}


class DctdcSafetyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.directory = Path(self.tmp.name)
        self.fit = self.directory / "out/root/run00012/run00012_BLC2_TDC_K.root"
        self.fit.parent.mkdir(parents=True)
        self.target = self.directory / "param/DCTDC/e72/DCTdcParam_run00012_K"
        self.decode = self.directory / "data/run00012_BcOut.root"
        self.decode.parent.mkdir()
        self.decode.write_bytes(b"fixture decode marker")
        os.utime(self.decode, (1000000, 1000000))
        self.template = self.directory / "param/DCTDC/DCTdcParam_e72_example"
        self.template.parent.mkdir(parents=True)
        self.template.write_text("# fixture constants\n" + "".join(
            f"{detector}\t{plane}\t{wire}\t999\t-0.8333333333\n"
            for detector in (101, 102, 103, 104) for plane in range(8) for wire in range(32)))

    def write_fit(self, values=None, input_token=None):
        values = candidate_values() if values is None else values
        with uproot.recreate(self.fit) as root:
            root["tree"] = values
            if input_token is not None:
                root["dc_tdc_input_token"] = input_token

    def keep_candidate(self, kept=((1, 2),), raw_nonempty=False):
        kept = set(kept)
        values = {key: ak.to_list(value) if isinstance(value, ak.Array) else value
                  for key, value in {**candidate_values(), **fit_metadata()}.items()}
        values["tdc_fit_keep_existing"] = [[0] * 4 for _ in range(8)]
        values["tdc_half_entries"] = [[160.] * 4 for _ in range(8)]
        values["tdc_half_wire_bounds"] = [[0, 15, 16, 31, 0, 15, 16, 31] for _ in range(8)]
        for plane, half in kept:
            values["tdc_p0_val"][plane][half] = float("nan")
            values["tdc_fit_keep_existing"][plane][half] = 1
            values["tdc_fit_valid"][plane][half] = 0
            values["tdc_fit_status"][plane][half] = -1
            values["tdc_fit_covariance"][plane][half] = -1
            values["tdc_fit_method"][plane][half] = "dc_tdc_no_entries_keep_existing"
            values["tdc_half_entries"][plane][half] = 0.
        with uproot.recreate(self.decode) as root:
            for plane in range(8):
                for side in ("a", "b"):
                    counts = np.ones((32, 10))
                    for half in range(4):
                        if (plane, half) in kept and (half < 2) == (side == "a"):
                            start = 0 if half % 2 == 0 else 16
                            counts[start:start + 16] = 0
                    if raw_nonempty and plane == 1 and side == "b":
                        counts[0, 0] = 1
                    root[f"BLC2{side}_CTDC_vs_HitPat_plane{plane}_K"] = (
                        counts, np.arange(33) - .5, np.arange(11))
        return {key: ak.Array(value) if isinstance(value, list) else value for key, value in values.items()}

    def write_keep(self, values=None):
        values = self.keep_candidate() if values is None else values
        self.write_fit(values, input_token=qa_session.input_token(self.decode.resolve()))

    def command(self):
        source = (
            "import pathlib,sys;"
            f"sys.path[:0]=[{str(REPO / 'calibration/scripts')!r},{str(REPO)!r}];"
            "from common.lib import config;"
            f"base=pathlib.Path({str(self.directory)!r});"
            "config.PARAM_DIR=base/'param';config.OUTPUT_DIR=base/'out';"
            "config.DATA_DIR=base/'data';config.ANALYZER_DIR=base;"
            "config.BACKUP_DIR=base/'backup';config.WORK_DIR=base/'tmp';"
            "from common.lib import param;param._verify_parent_chain=lambda *_:None;"
            "import update_param;"
            "sys.argv=['update_param.py','12','K','dctdc','--bcout'];"
            "update_param.main()"
        )
        return subprocess.run([sys.executable, "-c", source], text=True, capture_output=True, timeout=15)

    def config_context(self):
        stack = contextlib.ExitStack()
        for key, value in (("PARAM_DIR", "param"), ("OUTPUT_DIR", "out"), ("DATA_DIR", "data"),
                           ("BACKUP_DIR", "backup"), ("WORK_DIR", "tmp")):
            stack.enter_context(mock.patch.object(config, key, self.directory / value))
        stack.enter_context(mock.patch.object(config, "ANALYZER_DIR", self.directory))
        stack.enter_context(mock.patch("common.lib.param._verify_parent_chain"))
        stack.enter_context(mock.patch("common.lib.calib_recovery.assert_current"))
        stack.enter_context(mock.patch.object(sys, "argv", ["update_param.py", "12", "K", "dctdc", "--bcout"]))
        return stack

    def test_legacy_one_two_four_values_keep_exact_512_mapping(self):
        for count in (1, 2, 4):
            self.write_fit(candidate_values(count))
            data = update_dctdc.make_dictdata(str(self.fit))
            self.assertEqual(len(data), 512)
            for plane in range(8):
                for wire in range(32):
                    values = [100. + plane + side for side in range(count)]
                    a, b = ((values[0], values[2]) if wire < 16 else (values[1], values[3])) if count == 4 else (
                        values[0], values[-1])
                    self.assertEqual(data[f"103-{plane}-{wire}"], [a, -0.8333333333])
                    self.assertEqual(data[f"104-{plane}-{wire}"], [b, -0.8333333333])

    def test_legacy_ttree_and_blc1_mapping_are_supported(self):
        path = self.fit.with_name("run00012_BLC1_TDC_K.root")
        for count in (1, 2, 4):
            with uproot.recreate(path) as root:
                root.mktree("tree", candidate_values(count))
            data = update_dctdc.make_dictdata(str(path))
            self.assertEqual(len(data), 512)
            self.assertEqual({key.split("-")[0] for key in data}, {"101", "102"})
            self.assertEqual(data["101-0-0"][0], 100.)
            self.assertEqual(data["102-0-0"][0], 102. if count == 4 else (101. if count == 2 else 100.))

    def test_zero_negative_nonfinite_and_unsupported_lengths_rejected(self):
        for value in (0., -1., float("nan"), float("inf"), -float("inf")):
            values = candidate_values()
            raw = ak.to_list(values["tdc_p0_val"])
            raw[1][2] = value
            values["tdc_p0_val"] = ak.Array(raw)
            self.write_fit(values)
            with self.assertRaisesRegex(ValueError, "plane 1 b_lo"):
                update_dctdc.make_dictdata(str(self.fit))
        for count in (0, 3, 5):
            self.write_fit(candidate_values(count))
            with self.assertRaisesRegex(ValueError, "length 1, 2 or 4"):
                update_dctdc.make_dictdata(str(self.fit))

    def test_missing_duplicate_fractional_planes_and_missing_branch_rejected(self):
        for channels in ([0, 1, 2, 3, 4, 5, 6, 6], [0, 1, 2, 3, 4, 5, 6, 8],
                         [0, 1, 2, 3, 4, 5, 6, 7.5], [0, 1, 2, 3, 4, 5, 6, float("nan")]):
            values = candidate_values()
            values["ch"] = np.array(channels)
            self.write_fit(values)
            with self.assertRaises(ValueError):
                update_dctdc.make_dictdata(str(self.fit))
        values = candidate_values()
        values = {key: value[:7] for key, value in values.items()}
        self.write_fit(values)
        with self.assertRaisesRegex(ValueError, "missing planes"):
            update_dctdc.make_dictdata(str(self.fit))
        self.write_fit({"ch": np.arange(8)})
        with self.assertRaisesRegex(ValueError, "missing ch or tdc_p0_val"):
            update_dctdc.make_dictdata(str(self.fit))

    def test_optional_metadata_success_and_contradictions(self):
        values = {**candidate_values(), **fit_metadata()}
        for status in (0, 4000):
            for covariance in (2, 3):
                values["tdc_fit_status"] = ak.Array([[status] * 4 for _ in range(8)])
                values["tdc_fit_covariance"] = ak.Array([[covariance] * 4 for _ in range(8)])
                self.write_fit(values)
                self.assertEqual(len(update_dctdc.make_dictdata(str(self.fit))), 512)
        for name, invalid in (("tdc_fit_valid", 0), ("tdc_fit_status", 4),
                              ("tdc_fit_status", 5000), ("tdc_fit_covariance", 1),
                              ("tdc_fit_covariance", 99), ("tdc_fit_method", ""),
                              ("tdc_fit_method", "none"), ("tdc_fit_method", "invalid")):
            changed = {**candidate_values(), **fit_metadata()}
            rows = ak.to_list(changed[name])
            rows[1][2] = invalid
            changed[name] = ak.Array(rows)
            self.write_fit(changed)
            with self.subTest(name=name, invalid=invalid), self.assertRaisesRegex(ValueError, "plane 1 b_lo"):
                update_dctdc.make_dictdata(str(self.fit))
        partial = {**candidate_values(), "tdc_fit_valid": fit_metadata()["tdc_fit_valid"]}
        self.write_fit(partial)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            update_dctdc.make_dictdata(str(self.fit))
        short = {**candidate_values(), **fit_metadata()}
        short["tdc_fit_status"] = ak.Array([[0] * 2 for _ in range(8)])
        self.write_fit(short)
        with self.assertRaisesRegex(ValueError, "four half-channel"):
            update_dctdc.make_dictdata(str(self.fit))

    def test_actual_command_invalid_legacy_preserves_existing_bytes_and_absent_target(self):
        values = candidate_values()
        rows = ak.to_list(values["tdc_p0_val"])
        rows[1][2] = 0.
        values["tdc_p0_val"] = ak.Array(rows)
        self.write_fit(values)
        result = self.command()
        self.assertEqual(result.returncode, 3, result.stdout + result.stderr)
        self.assertFalse(self.target.exists())
        self.assertFalse(self.target.with_name(self.target.name + ".lock").exists())
        self.target.parent.mkdir(parents=True)
        before = self.template.read_bytes()
        self.target.write_bytes(before)
        result = self.command()
        self.assertEqual(result.returncode, 3, result.stdout + result.stderr)
        self.assertEqual(self.target.read_bytes(), before)
        reason = self.directory / "out/calib/run00012/last_check_reason.txt"
        self.assertIn("write_blocked:dctdc", reason.read_text())
        self.assertIn("plane 1 b_lo", reason.read_text())

    def test_actual_command_valid_legacy_writes_only_requested_chamber(self):
        for count in (1, 2, 4):
            self.write_fit(candidate_values(count))
            result = self.command()
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            rows = {tuple(line.split()[:3]): line.split()[3:] for line in self.target.read_text().splitlines()
                    if line and not line.startswith("#")}
            self.assertEqual(len(rows), 1024)
            self.assertEqual(rows[("101", "1", "16")][0], "999")
            expected = 102. if count == 4 else 101.
            self.assertEqual(float(rows[("103", "1", "16")][0]), expected)

    def test_second_validation_under_lock_prevents_creation_if_candidate_changes(self):
        self.write_fit()
        @contextlib.contextmanager
        def changed_on_lock(target):
            values = candidate_values()
            rows = ak.to_list(values["tdc_p0_val"])
            rows[1][2] = 0.
            values["tdc_p0_val"] = ak.Array(rows)
            self.write_fit(values)
            yield
        with self.config_context(), mock.patch.object(update_param, "exclusive_param_lock", side_effect=changed_on_lock):
            with self.assertRaises(SystemExit) as stopped:
                update_param.main()
        self.assertEqual(stopped.exception.code, 3)
        self.assertFalse(self.target.exists())

    def test_explicit_empty_half_retains_template_or_current_values_and_updates_496(self):
        for existing in (False, True):
            self.write_keep()
            if existing:
                self.target.write_text(self.template.read_text().replace("999", "1234"))
            before = { "-".join(line.split()[:3]): line for line in
                      (self.target if existing else self.template).read_text().splitlines()
                      if line and not line.startswith("#") }
            result = self.command()
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("kept 16 existing keys", result.stdout)
            after = {"-".join(line.split()[:3]): line for line in self.target.read_text().splitlines()
                     if line and not line.startswith("#")}
            for wire in range(16):
                self.assertEqual(after[f"104-1-{wire}"], before[f"104-1-{wire}"])
            self.assertEqual(float(after["104-1-16"].split()[3]), 104.)
            data = update_dctdc.make_dictdata(str(self.fit), input_path=self.decode)
            self.assertEqual(len(data), 496)
            self.assertEqual(set(data.kept_keys), {f"104-1-{wire}" for wire in range(16)})

    def test_forged_or_incomplete_keep_proof_is_rejected(self):
        for branch, invalid in (("tdc_half_entries", 1.), ("tdc_fit_valid", 1),
                                 ("tdc_fit_status", 0), ("tdc_fit_covariance", 3),
                                 ("tdc_fit_method", "dc_tdc_bounded_erfc"), ("tdc_p0_val", 0.)):
            values = self.keep_candidate()
            rows = ak.to_list(values[branch])
            rows[1][2] = invalid
            values[branch] = ak.Array(rows)
            self.write_keep(values)
            with self.subTest(branch=branch), self.assertRaisesRegex(ValueError, "unverified keep-existing"):
                update_dctdc.make_dictdata(str(self.fit), input_path=self.decode)
        for missing in ("tdc_half_entries", "tdc_half_wire_bounds", "tdc_fit_method"):
            values = self.keep_candidate()
            values.pop(missing)
            self.write_keep(values)
            with self.subTest(missing=missing), self.assertRaises(ValueError):
                update_dctdc.make_dictdata(str(self.fit), input_path=self.decode)
        self.write_keep(self.keep_candidate(raw_nonempty=True))
        with self.assertRaisesRegex(ValueError, "nonempty raw projection"):
            update_dctdc.make_dictdata(str(self.fit), input_path=self.decode)
        result = self.command()
        self.assertEqual(result.returncode, 3, result.stdout + result.stderr)
        self.assertFalse(self.target.exists())

    def test_kept_keys_must_exist_and_nonempty_failure_still_blocks_every_write(self):
        self.write_keep()
        text = "".join(line for line in self.template.read_text().splitlines(True)
                       if not line.startswith("104\t1\t0\t"))
        self.target.parent.mkdir(parents=True, exist_ok=True)
        self.target.write_text(text)
        result = self.command()
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(self.target.read_text(), text)
        values = self.keep_candidate()
        rows = ak.to_list(values["tdc_p0_val"])
        rows[2][0] = float("nan")
        values["tdc_p0_val"] = ak.Array(rows)
        self.write_keep(values)
        result = self.command()
        self.assertEqual(result.returncode, 3, result.stdout + result.stderr)
        self.assertEqual(self.target.read_text(), text)

    def test_all_empty_is_check_without_new_target(self):
        self.write_keep(self.keep_candidate(kept={(plane, half) for plane in range(8) for half in range(4)}))
        result = self.command()
        self.assertEqual(result.returncode, 3, result.stdout + result.stderr)
        self.assertIn("no usable nonempty half", result.stdout + result.stderr)
        self.assertFalse(self.target.exists())

    def test_run_dcprm_attempts_available_pdf_before_failure_notice_on_fit_or_update_check(self):
        args = SimpleNamespace(debug=False, force=False, bcin=False, kaon=True)
        self.write_fit()
        values = candidate_values()
        rows = ak.to_list(values["tdc_p0_val"])
        rows[1][2] = 0.
        values["tdc_p0_val"] = ak.Array(rows)
        self.write_fit(values)
        for fit_fails in (False, True):
            events = []
            session = {"meta": {}, "exec_id": "fixture"}
            def posted(*args, **kwargs):
                events.append("qa_pdf_attempt")
                self.assertEqual(kwargs["session"]["meta"]["fit_rc"], 3)
                return True, "posted fixture"
            def notified(*args, **kwargs):
                events.append("failure_notice")
                return True, "notified fixture"
            with self.config_context(), \
                    mock.patch.object(run_dcprm.runner, "require_bins", return_value=("BLC_TDC",)), \
                    mock.patch.object(run_dcprm.runner, "input_root", return_value=self.decode), \
                    mock.patch.object(run_dcprm.input_check, "require_run_chamber_identity"), \
                    mock.patch.object(run_dcprm, "_dc_session", return_value=session), \
                    mock.patch.object(run_dcprm.runner, "sh", side_effect=SystemExit(3) if fit_fails else None), \
                    mock.patch.object(run_dcprm.runner, "update_param", side_effect=lambda *a, **k: update_param.main()) as update, \
                    mock.patch.object(run_dcprm.dc_qa_slack, "try_post_after_dcprm", side_effect=posted), \
                    mock.patch.object(run_dcprm.slack_notify, "try_notify_failure", side_effect=notified):
                self.assertEqual(run_dcprm.do_t0(12, "K", args), 3)
            self.assertEqual(events, ["qa_pdf_attempt", "failure_notice"])
            self.assertEqual(update.call_count, 0 if fit_fails else 1)
            self.assertFalse(self.target.exists())


if __name__ == "__main__":
    unittest.main()
