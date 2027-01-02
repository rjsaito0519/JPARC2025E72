"""Hermetic main-loop coverage for joint D5/BLC1 convergence.

Only external decodes/fits, ROOT reads, runlist creation, locks and telemetry are
replaced. Argument parsing, pass order, geometry comparison, median gate and
convergence marker creation/reuse all execute the production implementation.
The added external translation response is a current valid no-update fixture;
its real marker/receipt hash binding still runs.
"""
from contextlib import contextmanager
import hashlib
import json
from pathlib import Path
import shlex
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calibration/scripts"))
import iterate_d5_align as align
import refine_d5_translation as translation
from common.lib import d5_alignment_proof as proof


class D5MainCycleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="d5-main-")
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.geometry = self.base / "param" / "DCGEO" / proof.config.SUB_DIR / "DCGeomParam_run00001_K"
        self.geometry.parent.mkdir(parents=True)
        self.template = self.base / "param" / "DCGEO" / "example" / "DCGeomParam_e72_example"
        self.template.parent.mkdir(parents=True)
        source_template = proof.config.PARAM_DIR / "DCGEO" / "example" / "DCGeomParam_e72_example"
        self.template.write_bytes(source_template.read_bytes())
        self.offset = ".01"
        self.write_geometry(self.offset)
        self.events = []
        self.lock_active = False
        self.positions = [0]
        self.position_offsets = []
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
        self.p("iterate_d5_align.lock_run", side_effect=self.run_lock)
        self.p("iterate_d5_align.calib_runlist.resolve_d5_mom", return_value=1.8)
        self.create = self.p("iterate_d5_align.calib_runlist.run_create_runlist",
                             side_effect=self.assert_setup_locked)
        self.p("iterate_d5_align.runner.sh", side_effect=self.driver)
        self.p("iterate_d5_align.decode_run.run_decode", side_effect=self.decode)
        self.fit = self.p("iterate_d5_align.iterate_dc_resi.run_fit_loop",
                          side_effect=self.fit_loop)
        self.p("run_d5.dcgeo_path", return_value=self.geometry)
        self.p("run_d5.require_standard_d5_geometry", return_value=None)
        self.p("run_d5.copy_matches", return_value=True)
        self.p("run_d5.d5_root", side_effect=lambda run, suffix, tag=None:
               self.roots["reference" if tag else "normal"])
        self.p("run_d5.chamber_root", side_effect=lambda run, chamber, suffix:
               self.roots[chamber])
        self.p("common.lib.d5_alignment_proof.config.PARAM_DIR", new=self.base / "param")
        self.p("common.lib.d5_alignment_proof.config.OUTPUT_DIR", new=self.base / "results")
        self.p("common.lib.d5_alignment_proof.root_paths", return_value={
            "d5":self.roots["normal"],"reference":self.roots["reference"],
            "bcin":self.roots["BcIn"],"bcout":self.roots["BcOut"]})
        self.p("common.lib.dcgeo_scope.embedded_root_text",
               side_effect=lambda root: self.embedded[Path(root)])
        self.p("iterate_d5_align.input_check.stale_params", return_value=[])
        self.p("iterate_d5_align.dc_residual_summary.read_medians",
               side_effect=self.read_medians)
        self.layer = self.p("run_d5.layer_qa", return_value=True)
        self.p("run_d5.d5_qa_slack.current_qa_pair", return_value=True)
        self.p("run_d5.do_qa", return_value=0)
        self.reason = self.p("common.lib.calib_anomaly.remember_check_reason")
        self.auto = self.p("common.lib.calib_auto.enabled", return_value=False)
        self.p("common.lib.calib_anomaly.read_check_reason", return_value="")
        # External response measurement is a hermetic valid/no-update fixture.
        # Keep real orchestration, marker construction and receipt hash checks.
        self.translation = self.p("refine_d5_translation.execute", side_effect=self.translation_no_update)
        self.p("refine_d5_translation.source_context", side_effect=self.translation_context)
        self.p("refine_d5_translation.validate_current_receipt", side_effect=self.valid_translation)
        self.p("common.lib.d5_residual_translation.validate_current_receipt", side_effect=self.valid_translation)
        self.p("common.lib.d5_evidence_receipt.valid_current_receipt", side_effect=self.valid_translation)
        self.progress = self.p("common.lib.calib_progress.note_substage")
        for name in ("info", "warn", "step"):
            self.p("iterate_d5_align.runner." + name)

    def translation_context(self, run, particle):
        self.assertEqual((run,particle),(1,"K"))
        return {"identity":{"run":run,"particle":particle,
                            "geometry":hashlib.sha256(self.geometry.read_bytes()).hexdigest()}}

    def valid_translation(self, run, particle, evidence):
        if evidence.get("identity") != self.translation_context(run,particle)["identity"]:
            return False
        try:
            proof.load_position_evidence(run,particle,tolerance_mm=.010)
            return (evidence.get("accepted") is True and
                    all(hashlib.sha256(Path(path).read_bytes()).hexdigest()==value
                        for path,value in evidence["artifacts"].items()))
        except (OSError,ValueError,KeyError):
            return False

    def translation_no_update(self, run, particle, *, local=False, apply=False, **kwargs):
        self.assertTrue(self.lock_active)
        self.assertFalse(local)
        self.assertTrue(apply)
        # The existing position measurement must already be current; this
        # fixture cannot turn an unsuccessful position/DC branch into success.
        proof.load_position_evidence(run,particle,tolerance_mm=.010)
        self.events.append(("translation_no_update",self.offset))
        qa=self.base/"translation_qa.pdf"
        qa.write_bytes(b"%PDF-hermetic translation QA")
        evidence={"policy":translation.POLICY,"run":run,"particle":particle,
                  "identity":self.translation_context(run,particle)["identity"],
                  "state":"checked_no_benefit","accepted":True,"applied":False,
                  "improved":False,"evaluated":True,"work":str(self.base),
                  "baseline_position_passed":True,"budget_s_total_um":0.,
                  "artifacts":{str(qa.resolve()):hashlib.sha256(qa.read_bytes()).hexdigest()}}
        receipt=translation.evidence_path(run,particle)
        receipt.parent.mkdir(parents=True,exist_ok=True)
        receipt.write_text(json.dumps(evidence))
        return evidence

    @contextmanager
    def run_lock(self, run):
        self.assertEqual(run, 1)
        self.assertFalse(self.lock_active)
        self.lock_active = True
        try:
            yield
        finally:
            self.lock_active = False

    def assert_setup_locked(self, *args, **kwargs):
        self.assertTrue(self.lock_active, "canonical runlist/conf setup ran before the run lock")

    def p(self, target, **kwargs):
        context = patch(target, **kwargs)
        mock = context.start()
        self.addCleanup(context.stop)
        return mock

    def write_geometry(self, offset):
        self.offset = offset
        lines = self.template.read_text().splitlines()
        updated = []
        for line in lines:
            fields = line.split("#", 1)[0].split()
            if len(fields) == 13 and fields[0] == "1" and fields[1] == "BLC1a-U1":
                fields[12] = str(offset)
                line = "\t".join(fields)
            updated.append(line)
        self.geometry.write_text("\n".join(updated) + "\n")

    def driver(self, command, **kwargs):
        words = shlex.split(command)
        operation = words[3]
        self.events.append((operation, self.offset))
        rc = self.positions.pop(0) if operation == "pos" else 0
        if operation == "pos" and self.position_offsets:
            self.write_geometry(self.position_offsets.pop(0))
        if operation == "pos" and rc == 0:
            # Simulate the successful external position fit, including its real
            # geometry/ROOT-bound evidence rather than bypassing proof validation.
            tol = float(next(w.split("=",1)[1] for w in words if w.startswith("--tol=")))
            proof.save_position_evidence(1,"K",
                {"dy_a":.001,"dy_b":.002,"s":.0005,"dy_err":.0001},tol)
        return rc, ""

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

        def bcout_snapshot():
            from common.lib import dcgeo_scope
            root = self.roots["BcOut"]
            return dcgeo_scope.snapshot(self.geometry)["BcOut"], root.read_bytes(), self.embedded[root]

        before = bcout_snapshot()
        with patch.object(sys, "argv", argv), self.assertRaises(SystemExit) as error:
            align.main()
        self.assertEqual(bcout_snapshot(), before, "D5 iteration modified BcOut")
        self.assertEqual(error.exception.code, expected)
        self.assertFalse(self.positions, "D5 position checks were not consumed")
        self.assertFalse(self.fits, "BLC1 tuning/checks were not consumed")


    def position_successes(self):
        return [call for call in self.progress.call_args_list
                if call.args[1] == "d5_align" and call.args[2].startswith("pos[")
                and call.kwargs == {"rc": 0, "status": "done"}]

    def assert_success_follows_verified_marker(self, run, step, stage, **kwargs):
        if stage.startswith("pos[") and kwargs.get("status") == "done":
            self.assertTrue(self.marker.is_file())
            self.assertTrue(any(e[:2] == ("fit", "d5_align_verify") for e in self.events))
            self.assertEqual(self.events[-1][:2], ("median", 2))

    def test_position_success_is_once_after_final_verification_and_marker(self):
        self.progress.side_effect = self.assert_success_follows_verified_marker
        self.fits = [("d5_align_verify", 0, None)]
        self.run_main(0, only_pass=2)
        self.assertEqual(len(self.position_successes()), 1)
        self.assertEqual(self.position_successes()[0].args[2], "pos[pass=2]")

    def test_plain_check_never_reuses_successful_position_text(self):
        self.positions = [align.runner.EXIT_CHECK]
        self.fits = []
        with patch.object(align, "run_d5_position_values", return_value={"position_fit_ok": "1"}) as read, \
             patch.object(align, "refine_translation") as refine:
            self.run_main(align.runner.EXIT_CHECK, only_pass=2)
        read.assert_not_called()
        refine.assert_not_called()
        self.assertFalse(self.position_successes())
        self.assertFalse(self.marker.exists())

    def test_translation_closure_emits_success_after_fresh_position_and_verification(self):
        from run_d5 import EXIT_TRANSLATION_READY
        self.positions = [EXIT_TRANSLATION_READY, 0]
        self.fits = [("d5_align_verify", 0, None)]
        self.progress.side_effect = self.assert_success_follows_verified_marker
        original = align.refine_translation
        calls = []
        def translation_boundary(*args):
            calls.append(True)
            if len(calls) == 1:
                # Model a position-only Ofs update from the bounded translation.
                self.events.append(("translation_apply", self.offset))
                self.write_geometry(".02")
                return True
            return original(*args)
        with patch.object(align, "run_d5_position_values", return_value={"position_fit_ok": "1"}), \
             patch.object(align, "refine_translation", side_effect=translation_boundary):
            self.run_main(0, only_pass=2)
        self.assertEqual(len(self.position_successes()), 1)
        self.assertEqual(self.position_successes()[0].args[2], "pos[pass=2]")
        self.assertEqual(self.events, [
            ("ref", ".01"), ("decode", "normal", ".01"),
            ("decode", "reference", ".01"), ("pos", ".01"),
            ("translation_apply", ".01"),
            ("ref", ".02"), ("decode", "normal", ".02"),
            ("decode", "reference", ".02"), ("decode", "BcIn", ".02"),
            ("pos", ".02"), ("fit", "d5_align_verify", ".02"),
            ("translation_no_update", ".02"),
            ("median", 1, ".02"), ("median", 2, ".02"),
        ])
        self.assertEqual(len(calls), 2)
        self.assertEqual(json.loads(self.marker.read_text())["pass"], 2)
        for name in ("normal", "reference", "BcIn"):
            self.assertEqual(self.embedded[self.roots[name]], self.geometry.read_text(), name)

    def test_existing_convergence_reverification_emits_its_own_success(self):
        self.fits = [("d5_align_verify", 0, None)]
        self.run_main(0, only_pass=2)
        self.progress.reset_mock()
        self.events.clear()
        self.positions = []
        self.fits = [("d5_align_verify", 0, None)]
        self.progress.side_effect = self.assert_success_follows_verified_marker
        self.run_main(0)
        self.assertEqual(len(self.position_successes()), 1)
        self.assertEqual(self.position_successes()[0].args[2], "pos[pass=1]")
        self.assertFalse(any(e[0] == "pos" for e in self.events))

    def test_failed_or_held_verification_never_emits_position_success(self):
        for rc in (1, 3):
            with self.subTest(rc=rc):
                self.progress.reset_mock()
                self.positions = [0]
                self.fits = [("d5_align_verify", rc, None)]
                self.run_main(rc, only_pass=2)
                self.assertFalse(self.position_successes())
                self.assertFalse(self.marker.exists())

    def test_failed_translation_closure_position_never_emits_success(self):
        from run_d5 import EXIT_TRANSLATION_READY
        self.positions = [EXIT_TRANSLATION_READY, 1]
        self.fits = []
        with patch.object(align, "run_d5_position_values", return_value={"position_fit_ok": "1"}), \
             patch.object(align, "refine_translation", return_value=True):
            self.run_main(1, only_pass=2)
        self.assertFalse(self.position_successes())
        self.assertFalse(self.marker.exists())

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
            ("translation_no_update", ".02"),
            ("median", 1, ".02"), ("median", 2, ".02"),
        ])
        proof = json.loads(self.marker.read_text())
        self.assertEqual((proof["schema"], proof["pass"]), (5, 2))
        self.assertTrue(proof["bcin_verified"])
        self.assertTrue(proof["median_checked"])
        self.assertEqual(proof["median_policy"], "manual_qa")
        self.assertEqual(proof["median_review_reason"], "")
        self.assertFalse(proof["manual_review_required"])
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

    def test_last_only_pass_with_bcin_ofs_write_stops_then_resume_redecodes_bcin(self):
        # The last allowed pass verifies BcIn, whose native residual fit writes a
        # new BLC1 Ofs. It must stop CHECK without a success marker. On resume,
        # the stale BcIn decode is replaced before verification and manual warning.
        self.medians[1] = 5.72
        self.fits = [("d5_align_verify", 0, ".02")]
        self.run_main(3, only_pass=3, maximum=3)
        self.assertFalse(self.marker.exists())
        self.assertIn("d5_bcin_recheck_required", self.reason.call_args.args[1])
        self.assertFalse(any(e[:2] == ("decode", "BcIn") for e in self.events))

        self.events.clear()
        self.positions = [0]
        self.fits = [("d5_align_verify", 0, None)]
        self.run_main(0, only_pass=3, maximum=3)
        bcin_i = next(i for i,e in enumerate(self.events) if e[:2] == ("decode", "BcIn"))
        verify_i = next(i for i,e in enumerate(self.events) if e[:2] == ("fit", "d5_align_verify"))
        self.assertLess(bcin_i, verify_i)
        proof = json.loads(self.marker.read_text())
        self.assertTrue(proof["manual_review_required"])
        self.assertIn("BLC1", proof["median_review_reason"])
        self.assertTrue(align.d5_already_converged(1, True))

        # A later geometry change invalidates the warning proof. The real
        # --only-pass path must not skip and must refresh BcIn before fitting.
        self.write_geometry(".03")
        self.assertFalse(align.d5_already_converged(1, True))
        self.events.clear()
        self.positions = [0]
        self.fits = [("d5_align_verify", 0, None)]
        self.run_main(0, only_pass=3, maximum=3)
        bcin_i = next(i for i,e in enumerate(self.events) if e[:2] == ("decode", "BcIn"))
        verify_i = next(i for i,e in enumerate(self.events) if e[:2] == ("fit", "d5_align_verify"))
        self.assertLess(bcin_i, verify_i)

    def test_outside_median_warns_without_extra_tuning_or_decode(self):
        for blc, median in ((1,5.72),(2,-6.0)):
            with self.subTest(blc=blc,median=median):
                self.events.clear()
                self.medians={1:0.0,2:0.0}
                self.medians[blc]=median
                self.positions=[0]
                self.fits=[("d5_align_verify",0,None)]
                self.run_main(0,only_pass=2)
                self.assertEqual([e for e in self.events if e[0]=="fit"],
                                 [("fit","d5_align_verify",".01")])
                self.assertEqual([e[1] for e in self.events if e[0]=="decode"],
                                 ["normal","reference"])
                self.assertEqual(len([e for e in self.events if e[0]=="ref"]),1)
                proof=json.loads(self.marker.read_text())
                self.assertEqual(proof["schema"],5)
                self.assertTrue(proof["manual_review_required"])
                self.assertIn(f"BLC{blc}",proof["median_review_reason"])
                self.assertTrue(align.d5_already_converged(1,True))
                self.reason.assert_not_called()
                self.marker.unlink()

    def test_verification_geometry_update_returns_to_real_next_d5_pass(self):
        self.fits=[("d5_align_verify",0,".02"),("d5_align_verify",0,None)]
        self.positions=[0,0]
        self.run_main(0)
        self.assertEqual([event for event in self.events if event[0]=="ref"],
                         [("ref",".01"),("ref",".02")])
        self.assertEqual(json.loads(self.marker.read_text())["pass"],2)
        self.assertEqual([event[1] for event in self.events if event[0]=="decode"],
                         ["normal","reference","normal","reference","BcIn"])

    def test_only_pass_above_max_iter_keeps_single_pass_semantics(self):
        self.positions = [2]
        self.run_main(3, only_pass=4, maximum=3)
        self.assertIn(("pos", ".01"), self.events)
        self.assertFalse(any(event[0] == "decode" and event[1] == "BcIn" for event in self.events))

    def test_automatic_mode_outside_medians_stop_without_extra_tuning(self):
        self.auto.return_value=True
        for blc,median in ((1,5.72),(2,-6.0)):
            with self.subTest(blc=blc,median=median):
                self.events.clear()
                self.medians={1:0.0,2:0.0}
                self.medians[blc]=median
                self.positions=[0]
                self.fits=[("d5_align_verify",0,None)]
                self.run_main(3,only_pass=2)
                self.assertFalse(self.marker.exists())
                self.assertEqual([e[1] for e in self.events if e[0]=="decode"],
                                 ["normal","reference"])
                self.assertIn("residual_median_outside:",self.reason.call_args.args[1])

    def test_unmeasured_final_medians_never_certify_success(self):
        for blc,median in ((1,None),(2,None),(1,float("nan")),(2,float("inf"))):
            with self.subTest(blc=blc,median=median):
                self.events.clear()
                self.medians={1:0.0,2:0.0}
                self.medians[blc]=median
                self.positions=[0]
                self.fits=[("d5_align_verify",0,None)]
                self.run_main(3,only_pass=2)
                self.assertFalse(self.marker.exists())
                self.assertIn("residual_median_unavailable:",self.reason.call_args.args[1])

    def test_automatic_mode_does_not_skip_manual_review_marker(self):
        self.medians[1]=5.72
        self.fits=[("d5_align_verify",0,None)]
        self.run_main(0,only_pass=2)
        self.events.clear()
        self.auto.return_value=True
        self.positions=[0]
        self.fits=[("d5_align_verify",0,None)]
        self.run_main(3,only_pass=3)
        self.assertEqual(self.events[0],("ref",".01"))
        self.assertIn("residual_median_outside:",self.reason.call_args.args[1])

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
        self.assertEqual(json.loads(self.marker.read_text())["schema"], 5)
        self.events.clear()
        self.roots["BcOut"].write_text("changed BcOut decoded input\n")
        self.positions = [0]
        self.fits = [("d5_align_verify", 0, None)]
        self.run_main(0, only_pass=3)
        self.assertEqual(self.events[0], ("ref", ".01"))
        self.assertEqual(json.loads(self.marker.read_text())["pass"], 3)


if __name__ == "__main__":
    unittest.main()
