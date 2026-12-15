"""Hermetic main-loop coverage for joint D5/BLC1 convergence.

Only external decodes/fits, ROOT reads, runlist creation, locks and telemetry are
replaced. Argument parsing, pass order, geometry comparison, median gate and
convergence marker creation/reuse all execute the production implementation.
"""
from contextlib import nullcontext
import json
from pathlib import Path
import shlex
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calibration/scripts"))
import iterate_d5_align as align


class D5MainCycleTests(unittest.TestCase):
    TEXT = ("1 BLC1a-U1 0 0 0 0 0 0 0 .2 0 8 {offset}\n"
            "1001 BLC2a-U1 0 0 0 0 0 0 0 .2 0 5 .02\n")

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="d5-main-")
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.geometry = self.base / "DCGeom.param"
        self.offset = ".01"
        self.write_geometry(self.offset)
        self.events = []
        self.positions = [0]
        self.fits = []
        self.medians = {1: 0.0, 2: 0.0}
        self.marker = self.base / "calib" / "d5_converged.txt"
        self.runlists = self.base / "runlists"
        scratch = self.runlists / "scratch" / "d5"
        scratch.mkdir(parents=True)
        self.normal_list = scratch / "d5_00001.yml"
        self.reference_list = scratch / "d5bc1reso_00001.yml"
        self.bcin_list = self.runlists / "bcin.yml"
        for path in (self.normal_list, self.reference_list, self.bcin_list):
            path.write_text("private test runlist\n")
        self.roots = {name: self.base / (name + ".root")
                      for name in ("normal", "reference", "BcIn", "BcOut")}
        self.embedded = {}
        for path in self.roots.values():
            path.write_text("private decoded input\n")
            self.embedded[path] = self.geometry.read_text()
        self.decode_count = 0
        self.p("iterate_d5_align.MYRUN", new=self.bcin_list)
        self.p("iterate_d5_align.RUNLIST_DIR", new=self.runlists)
        self.p("iterate_d5_align.d5_converged_path", return_value=self.marker)
        self.p("iterate_d5_align.lock_run", side_effect=lambda run: nullcontext())
        self.p("iterate_d5_align.calib_runlist.resolve_d5_mom", return_value=1.8)
        self.create = self.p("iterate_d5_align.calib_runlist.run_create_runlist")
        self.p("iterate_d5_align.runner.sh", side_effect=self.driver)
        self.p("iterate_d5_align.decode_run.run_decode", side_effect=self.decode)
        self.fit = self.p("iterate_d5_align.iterate_dc_resi.run_fit_loop",
                          side_effect=self.fit_loop)
        self.p("run_d5.dcgeo_path", return_value=self.geometry)
        self.p("run_d5.d5_root", side_effect=lambda run, suffix, tag=None:
               self.roots["reference" if tag else "normal"])
        self.p("run_d5.chamber_root", side_effect=lambda run, chamber, suffix:
               self.roots[chamber])
        self.p("common.lib.dcgeo_scope.embedded_root_text",
               side_effect=lambda root: self.embedded[Path(root)])
        self.p("iterate_d5_align.input_check.stale_params", return_value=[])
        self.p("iterate_d5_align.dc_residual_summary.read_medians",
               side_effect=self.read_medians)
        self.layer = self.p("run_d5.layer_qa", return_value=True)
        self.reason = self.p("common.lib.calib_anomaly.remember_check_reason")
        self.p("common.lib.calib_anomaly.read_check_reason", return_value="")
        self.p("common.lib.calib_progress.note_substage")
        for name in ("info", "warn", "step"):
            self.p("iterate_d5_align.runner." + name)

    def p(self, target, **kwargs):
        context = patch(target, **kwargs)
        mock = context.start()
        self.addCleanup(context.stop)
        return mock

    def write_geometry(self, offset):
        self.offset = offset
        self.geometry.write_text(self.TEXT.format(offset=offset))

    def driver(self, command, **kwargs):
        words = shlex.split(command)
        operation = words[3]
        self.events.append((operation, self.offset))
        return (self.positions.pop(0) if operation == "pos" else 0), ""

    def decode(self, runlist, *, local=False, **kwargs):
        self.assertFalse(local)
        name = {self.normal_list: "normal", self.reference_list: "reference",
                self.bcin_list: "BcIn"}[Path(runlist)]
        self.events.append(("decode", name, self.offset))
        root = self.roots[name]
        self.decode_count += 1
        root.write_text("decode " + str(self.decode_count) + "\n")
        self.embedded[root] = self.geometry.read_text()

    def fit_loop(self, *args, **kwargs):
        step = kwargs["dispatch_step"]
        self.events.append(("fit", step, self.offset))
        self.assertFalse(kwargs["do_preflight"])
        self.assertEqual(args[:6], (1, "resi", True, True, False, 4))
        self.assertEqual(args[6], self.bcin_list)
        self.assertFalse(kwargs["local"])
        expected, rc, offset = self.fits.pop(0)
        self.assertEqual(step, expected)
        if offset is not None:
            self.write_geometry(offset)
        return rc

    def read_medians(self, root, *, run, blc, particle):
        self.assertEqual((run, particle), (1, "K"))
        self.assertEqual(Path(root), self.roots["BcIn" if blc == 1 else "BcOut"])
        self.events.append(("median", blc, self.offset))
        return [{"detector": f"BLC{blc}{side}", "plane": plane,
                 "name": align.dc_residual_summary.PLANE_NAMES[plane],
                 "median_um": self.medians[blc]}
                for side in ("a", "b") for plane in range(8)]

    def run_main(self, expected, *, only_pass=None, maximum=3):
        argv = ["iterate_d5_align.py", "1", "--kaon", "--max-iter", str(maximum),
                "--bcin-max-iter", "4", "--bcin-runlist", str(self.bcin_list)]
        if only_pass is not None:
            argv += ["--only-pass", str(only_pass)]
        with patch.object(sys, "argv", argv), self.assertRaises(SystemExit) as error:
            align.main()
        self.assertEqual(error.exception.code, expected)
        self.assertFalse(self.positions, "D5 position checks were not consumed")
        self.assertFalse(self.fits, "BLC1 tuning/checks were not consumed")

    def test_not_converged_tunes_then_both_d5_decodes_use_updated_geometry(self):
        self.positions = [2, 0]
        self.fits = [("d5_align", 0, ".02"), ("d5_align_verify", 0, None)]
        self.run_main(0)
        self.assertEqual(self.events, [
            ("ref", ".01"), ("decode", "normal", ".01"),
            ("decode", "reference", ".01"), ("pos", ".01"),
            ("decode", "BcIn", ".01"), ("fit", "d5_align", ".01"),
            ("ref", ".02"), ("decode", "normal", ".02"),
            ("decode", "reference", ".02"), ("pos", ".02"),
            ("decode", "BcIn", ".02"), ("fit", "d5_align_verify", ".02"),
            ("median", 1, ".02"), ("median", 2, ".02"),
        ])
        proof = json.loads(self.marker.read_text())
        self.assertEqual((proof["schema"], proof["pass"]), (3, 2))
        self.assertTrue(proof["bcin_verified"])
        self.assertTrue(proof["median_checked"])
        self.assertEqual(proof["median_tolerance_um"], 5.0)
        self.assertTrue(align.d5_already_converged(1, True))
        self.layer.assert_called_once_with(1, "K")
        self.assertEqual(self.create.call_args_list[0].args, ("--d5", 1, "K"))
        self.assertEqual(self.create.call_args_list[1].args, ("--bcin", 1, "K_resi"))

    def test_only_pass_with_changed_ofs_waits_for_next_pass_without_marker(self):
        self.fits = [("d5_align_verify", 0, ".02")]
        self.run_main(0, only_pass=2)
        self.assertFalse(self.marker.exists())
        self.assertEqual(self.offset, ".02")
        self.assertFalse(any(event[0] == "median" for event in self.events))

    def test_last_pass_with_changed_ofs_requires_check(self):
        self.fits = [("d5_align_verify", 0, ".02")]
        self.run_main(3, only_pass=3)
        self.assertFalse(self.marker.exists())
        self.assertIn("d5_bcin_recheck_required", self.reason.call_args.args[1])

    def test_bcin_median_retune_returns_to_real_next_d5_pass(self):
        self.medians[1] = 5.72
        self.fits = [("d5_align_verify", 0, None), ("d5_align", 0, ".02"),
                     ("d5_align_verify", 0, None)]
        self.positions = [0, 0]
        original_fit = self.fit_loop
        def fit_and_improve(*args, **kwargs):
            rc = original_fit(*args, **kwargs)
            if kwargs["dispatch_step"] == "d5_align":
                self.medians[1] = 0.0
            return rc
        self.fit.side_effect = fit_and_improve
        self.run_main(0)
        self.assertEqual([event for event in self.events if event[0] == "ref"],
                         [("ref", ".01"), ("ref", ".02")])
        self.assertEqual(json.loads(self.marker.read_text())["pass"], 2)

    def test_bad_or_unmeasured_final_medians_never_certify_success(self):
        for blc, median in ((1, 5.72), (2, -6.0), (2, None)):
            with self.subTest(blc=blc, median=median):
                self.events.clear()
                self.medians = {1: 0.0, 2: 0.0}
                self.medians[blc] = median
                self.positions = [0]
                self.fits = [("d5_align_verify", 0, None)]
                if blc == 1:
                    self.fits.append(("d5_align", 0, None))
                self.run_main(3, only_pass=2)
                self.assertFalse(self.marker.exists())
                self.assertIn("residual_median_", self.reason.call_args.args[1])

    def test_verification_skip_never_becomes_final_success(self):
        self.fits = [("d5_align_verify", 4, None)]
        self.run_main(3, only_pass=2)
        self.assertFalse(self.marker.exists())
        self.assertFalse(any(event[0] == "median" for event in self.events))
        self.assertIn("d5_bcin_verify_incomplete", self.reason.call_args.args[1])

    def test_valid_new_marker_skips_subsequent_pass(self):
        self.fits = [("d5_align_verify", 0, None)]
        self.run_main(0, only_pass=2)
        self.assertTrue(self.marker.exists())
        self.events.clear()
        self.run_main(4, only_pass=3)
        self.assertEqual(self.events, [])

    def test_legacy_or_stale_marker_does_not_skip_confirmation(self):
        self.marker.parent.mkdir(parents=True)
        self.marker.write_text("pass=1\n")
        self.fits = [("d5_align_verify", 0, None)]
        self.run_main(0, only_pass=2)
        self.assertEqual(json.loads(self.marker.read_text())["schema"], 3)
        self.events.clear()
        self.roots["BcOut"].write_text("changed BcOut decoded input\n")
        self.positions = [0]
        self.fits = [("d5_align_verify", 0, None)]
        self.run_main(0, only_pass=3)
        self.assertEqual(self.events[0], ("ref", ".01"))
        self.assertEqual(json.loads(self.marker.read_text())["pass"], 3)


if __name__ == "__main__":
    unittest.main()
