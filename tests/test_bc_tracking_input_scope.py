"""DC tracking guards follow the managers actually loaded by the decoder."""
import contextlib
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from common.lib import calib_anomaly, calib_progress, decode_run, input_check, runner
from calibration.scripts import iterate_dc_resi as residual


class BcTrackingInputScopeTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="dc-input-scope-")
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        self.params = {}
        for key in ("USER", "HDPRM", "HDPHC", "DCGEO", "DCTDC", "DCDRFT"):
            path = self.base / key
            path.write_text(key + " initial\n")
            os.utime(path, (1, 1))
            self.params[key] = path
        self.conf = self.base / "analyzer.conf"
        self.conf.write_text("".join(f"{key}: {path.name}\n" for key, path in self.params.items()))
        self.runlist = self.base / "bc.yml"
        self.stat_dir = self.base / "stat"
        self.stat_dir.mkdir()
        (self.stat_dir / "bc.json").write_text(json.dumps({"run00012": {"stat": "DONE"}}))
        for owner, name, value in (
            (input_check, "RUNLIST_DIR", self.base),
            (decode_run, "STAT_DIR", self.stat_dir),
            (input_check.config, "DATA_DIR", self.base),
            (input_check.config, "OUTPUT_DIR", self.base / "output"),
            (residual, "MYRUN", self.conf),
            (residual, "RUN_DCPRM", self.conf),
        ):
            context = patch.object(owner, name, value)
            context.start()
            self.addCleanup(context.stop)
        self.tag = "BcIn"
        self.select("BcIn")

    def select(self, tag, binary=None):
        self.tag = tag
        self.root = self.base / f"run00012_{tag}_K.root"
        self.root.write_text("decoded")
        os.utime(self.root, (100, 100))
        link = self.base / f"run00012_{tag}.root"
        if not link.exists():
            link.symlink_to(self.root)
        self.runlist.write_text(
            f"WORKDIR: {self.base}\nDEFAULT:\n  conf: analyzer.conf\n"
            f"  bin: /immutable/version/{binary or tag + 'Tracking'}\n"
            f"RUN:\n  run00012:\n    root: {self.root}\n"
        )
        for path in self.params.values():
            os.utime(path, (1, 1))
        return link

    def make_newer(self, *keys):
        for key in keys:
            os.utime(self.params[key], (200, 200))

    def test_native_bcin_and_bcout_ignore_only_hodo_changes(self):
        for tag in ("BcIn", "BcOut"):
            with self.subTest(tag=tag):
                link = self.select(tag)
                self.make_newer("HDPRM", "HDPHC")
                with patch.dict(os.environ, {"E72_CALIB_DISPATCH": "1"}), \
                        patch.object(input_check, "_ask") as ask, \
                        contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(link, runner.input_root(12, tag, "K", False))
                ask.assert_not_called()

    def test_every_consumed_parameter_still_stops_both_native_dc_guards(self):
        for tag in ("BcIn", "BcOut"):
            for key in ("USER", "DCGEO", "DCTDC", "DCDRFT"):
                with self.subTest(tag=tag, key=key):
                    self.select(tag)
                    self.make_newer(key)
                    with patch.dict(os.environ, {"E72_CALIB_DISPATCH": "1"}), \
                            patch.object(calib_anomaly, "remember_check_reason"), \
                            contextlib.redirect_stdout(io.StringIO()), self.assertRaises(SystemExit) as stopped:
                        runner.input_root(12, tag, "K", False)
                    self.assertEqual(stopped.exception.code, runner.EXIT_CHECK)

    def test_explicit_dc_scope_retains_particle_and_missing_chamber_guards(self):
        for tag in ("BcIn", "BcOut"):
            self.select(tag)
            with contextlib.redirect_stdout(io.StringIO()), self.assertRaises(SystemExit) as stopped:
                runner.input_root(12, tag, "Pi", False)
            self.assertEqual(stopped.exception.code, runner.EXIT_FAIL)
        (self.base / "run00012_BcOut.root").unlink()
        with contextlib.redirect_stdout(io.StringIO()), self.assertRaises(SystemExit) as stopped:
            runner.input_root(12, "BcOut", "K", False)
        self.assertEqual(stopped.exception.code, runner.EXIT_FAIL)

    def test_generic_unknown_caller_keeps_strict_hodo_parameter_default(self):
        self.select("Mystery", binary="UnknownDecoder")
        self.make_newer("HDPRM", "HDPHC")
        self.assertEqual(2, len(input_check.stale_params(self.root, "K")))
        with patch.dict(os.environ, {"E72_CALIB_DISPATCH": "1"}), \
                patch.object(calib_anomaly, "remember_check_reason"), \
                contextlib.redirect_stdout(io.StringIO()), self.assertRaises(SystemExit) as stopped:
            runner.input_root(12, "Mystery", "K", False)
        self.assertEqual(stopped.exception.code, runner.EXIT_CHECK)

    def run_residual(self):
        return residual.run_fit_loop.__wrapped__(
            12, "resi", self.tag == "BcIn", True, False, 1, self.runlist, False,
        )

    def test_residual_preflight_does_not_redecode_for_hodo_only_changes(self):
        for tag in ("BcIn", "BcOut"):
            self.select(tag)
            self.make_newer("HDPRM", "HDPHC")
            with patch.object(decode_run, "run_decode") as decode, \
                    patch.object(runner, "sh", return_value=(0, "")), \
                    patch.object(calib_progress, "note_substage"), \
                    contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(runner.EXIT_OK, self.run_residual())
            decode.assert_not_called()

    def test_residual_preflight_still_decodes_each_relevant_change_and_blocks_failed_decode(self):
        for tag in ("BcIn", "BcOut"):
            for key in ("USER", "DCGEO", "DCTDC", "DCDRFT"):
                with self.subTest(tag=tag, key=key):
                    self.select(tag)
                    self.make_newer(key)
                    with patch.object(decode_run, "run_decode", side_effect=SystemExit(runner.EXIT_FAIL)) as decode, \
                            patch.object(runner, "sh") as fit, \
                            contextlib.redirect_stdout(io.StringIO()), self.assertRaises(SystemExit):
                        self.run_residual()
                    decode.assert_called_once()
                    fit.assert_not_called()

    def test_dc_decode_hodo_updates_do_not_repeat(self):
        for tag in ("BcIn", "BcOut"):
            self.select(tag)
            def myrun(*args, **kwargs):
                self.params["HDPRM"].write_text(self.params["HDPRM"].read_text() + " new Hodo gain")
                self.params["HDPHC"].write_text(self.params["HDPHC"].read_text() + " new Hodo correction")
                self.root.write_text("new decode")
                return 0, ""
            with patch.object(runner, "sh", side_effect=myrun) as shell, \
                    contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(0, decode_run.run_decode(self.runlist))
            self.assertEqual(1, shell.call_count)

    def test_dc_decode_snapshot_still_tracks_every_consumed_parameter(self):
        for tag in ("BcIn", "BcOut"):
            for key in ("USER", "DCGEO", "DCTDC", "DCDRFT"):
                with self.subTest(tag=tag, key=key):
                    self.select(tag)
                    before = decode_run.calibration_inputs(self.runlist)
                    self.params[key].write_text(self.params[key].read_text() + " changed")
                    self.assertNotEqual(before, decode_run.calibration_inputs(self.runlist))

    def test_mixed_and_unknown_decode_lists_keep_hodo_dependencies(self):
        for binary in ("Hodoscope", "UnknownDecoder"):
            self.select("BcIn")
            with self.runlist.open("a") as stream:
                stream.write(f"  other:\n    bin: ./bin/{binary}\n"
                             "    conf: analyzer.conf\n    root: other.root\n")
            before = decode_run.calibration_inputs(self.runlist)
            self.params["HDPHC"].write_text(binary + " new correction")
            self.assertNotEqual(before, decode_run.calibration_inputs(self.runlist))

    def test_dc_failed_decode_is_not_accepted_as_fresh_qa_input(self):
        self.select("BcIn")
        def failed_myrun(*args, **kwargs):
            self.root.write_text("fresh but failed")
            return runner.EXIT_FAIL, "actual decoder failed"
        with patch.object(runner, "sh", side_effect=failed_myrun), \
                patch.object(decode_run, "publish_attempt_roots") as publish, \
                contextlib.redirect_stdout(io.StringIO()), self.assertRaises(SystemExit):
            decode_run.run_decode(self.runlist)
        publish.assert_not_called()


if __name__ == "__main__":
    unittest.main()
