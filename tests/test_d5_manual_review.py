"""Manual D5 exception guards, current receipts and invalidation."""
import json
import tempfile
import time
import unittest
from contextlib import ExitStack
from datetime import datetime, timezone
from pathlib import Path
from unittest.mock import patch

import numpy as np
import uproot

from common.lib import d5_manual_review as review

_REAL_INPUTS = review._inputs


class ManualReviewTests(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.temp = self.stack.enter_context(tempfile.TemporaryDirectory(
            prefix="manual_review_test_", dir=review.config.WORK_DIR))
        self.base = Path(self.temp)
        for key in ("OUTPUT_DIR", "WORK_DIR", "PARAM_DIR", "DATA_DIR", "DECODE_DIR", "SCRATCH_DIR"):
            value = self.base / key.lower()
            value.mkdir()
            self.stack.enter_context(patch.object(review.config, key, value))
        self.stack.enter_context(patch.object(review.config, "SUB_DIR", "test"))
        self.run, self.particle = 3777, "K"
        self.reason = review.REASON + " dy_b=-10.54um err=10.70um; no position update"
        self.roots = review.d5_alignment_proof.root_paths(self.run, self.particle)
        for key, root in self.roots.items():
            root.parent.mkdir(parents=True, exist_ok=True)
            if key in ("d5", "reference"):
                root.write_bytes(b"position input")
                continue
            blc = 1 if key == "bcin" else 2
            with uproot.recreate(root) as output:
                tree_name = "bcin" if blc == 1 else "bcout"
                output.mktree(tree_name, {"run_number": "int32"})
                output[tree_name].extend({"run_number": np.array([self.run], dtype=np.int32)})
                for side in ("a", "b"):
                    for plane in range(8):
                        output[f"BLC{blc}{side}_Track_Residual_plane{plane}_K"] = (
                            np.array([10., 10.]), np.array([-.01, 0., .01]))
            alias = review.config.DATA_DIR / f"run03777_{'BcIn' if key == 'bcin' else 'BcOut'}.root"
            alias.symlink_to(root)
        template = review.config.ANALYZER_DIR / "param/DCGEO/example/DCGeomParam_e72_example"
        template_dir = review.config.PARAM_DIR / "DCGEO/example"
        template_dir.mkdir(parents=True, exist_ok=True)
        (template_dir / template.name).write_bytes(template.read_bytes())
        self.geometry = review.config.PARAM_DIR / "DCGEO/test/DCGeomParam_run03777_K"
        self.geometry.parent.mkdir(parents=True)
        self.geometry.write_bytes(template.read_bytes())
        self.tracking = self.base / "tracking.param"
        self.tracking.write_text("current tracking")
        self.stack.enter_context(patch.object(review, "_inputs", side_effect=lambda *a: {
            "tracking": review._pin(self.tracking)}))
        self.stack.enter_context(patch.object(review, "_approved_bcout", return_value={"subject_sha": "normal-approval"}))
        self.folder = review.config.OUTPUT_DIR / "calib/run03777"
        self.folder.mkdir(parents=True)
        self.fit = review.config.WORK_DIR / "d5_align/run03777/d5_pos_review_run03777_K.txt"
        self.fit.parent.mkdir(parents=True)
        self.fit.write_text(
            "run 3777\nposition_fit_ok 1\n"
            + "".join(f"{k}_fit_ok 1\n{k}_fit_status 0\n" for k in ("dy_a", "dy_b", "ddxu"))
            + f"d5_root {self.roots['d5']}\nd5ref_root {self.roots['reference']}\ndcgeo {self.geometry}\n"
            + "dy_a_mm -0.00648\ndy_b_mm -0.01054\ndy_a_err_mm 0.01070\ndy_b_err_mm 0.00915\n"
            + "blc1_ab_opposite_shift_s_mm -0.00338\n")
        self.pos_journal = self.folder / "d5_pos_K.txt"
        self.position_journal()
        self.dc_fit = review.config.OUTPUT_DIR / "root/run03777/run03777_BLC1_residual_K.root"
        self.dc_fit.parent.mkdir(parents=True)
        self.dc_means = np.array([[0., .001]] * 8)
        self.dc_output()
        self.dc_journal = self.folder / "dc_BLC1_resi_K.txt"
        correction = {str(1 + p + i * 8): -self.dc_means[p][i] for p in range(8) for i in range(2)}
        self.dc_journal.write_text("date\tBLC1\t0.001\tconverged\tapply=" + review._apply(
            [review.qa_session.input_token(review.config.DATA_DIR / "run03777_BcIn.root")], correction) + "\n")
        now = time.time()
        self.manifests = []
        for index, mode in enumerate(("pos_review", "plane_resi_qa")):
            exec_id = f"execution{index}"
            folder = review.qa_session.manifest_dir(self.run)
            sealed = folder / exec_id / "book.pdf"
            sealed.parent.mkdir(parents=True)
            sealed.write_bytes(b"%PDF-current-QA")
            dt = lambda t: datetime.fromtimestamp(t, timezone.utc).isoformat()
            data = {"exec_id": exec_id, "run": self.run,
                    "meta": {"family": "d5", "mode": mode, "particle": "kaon", "d5_pass": 7},
                    "input_token": review.qa_session.input_token(self.roots["d5"]),
                    "started_at": dt(now - 20 if index == 0 else now + 1),
                    "finished_at": dt(now if index == 0 else now + 2),
                    "params": [{"name": self.geometry.name, "sha": review.qa_session.file_sha256(self.geometry),
                                "role": "fit_input"}],
                    "outputs": [{"name": sealed.name, "path": str(sealed),
                                 "sha": review.qa_session.file_sha256(sealed)}]}
            path = folder / f"{exec_id}.json"
            path.write_text(json.dumps(data))
            self.manifests.append(path)

    def dc_output(self):
        with uproot.recreate(self.dc_fit) as output:
            output.mktree("tree", {"residual_p0_val": "2 * float64", "residual_p1_val": "2 * float64",
                                  "residual_fit_status": "2 * int32"})
            output["tree"].extend({"residual_p0_val": self.dc_means,
                                  "residual_p1_val": np.full((8, 2), .001),
                                  "residual_fit_status": np.zeros((8, 2), dtype=np.int32)})

    def position_journal(self):
        apply = review._apply([review.qa_session.input_token(self.roots[k]) for k in ("d5", "reference")],
                              {"BLC1a": [-.00338, -.00648], "BLC1b": [.00338, -.01054]})
        self.pos_journal.write_text("date\tBLC1\t1.054\tsettled\t"
            "position_policy=hard_tol_v1 tol_mm=0.01 usable_measurement=0 "
            "dy_a=-0.00648 dy_b=-0.01054 err=0.01070 s=-0.00338 apply=" + apply + "\n")

    def build(self):
        return review.build(self.run, self.particle, self.reason)

    def translation_fixture(self, *, generation=False, dominates=False):
        import hashlib
        driver = review._translation_driver()
        identity = {"policy": driver.POLICY, "run": self.run, "particle": self.particle,
                    "parameters": {"DCGEO": driver.digest(self.geometry)},
                    "parameter_paths": {"DCGEO": str(self.geometry)},
                    "binary": driver.digest(self.tracking),
                    "binary_path": str(self.tracking),
                    "raw": driver.token(self.roots["reference"])}
        events = 100
        key = json.dumps({"identity": identity, "probe_events": events}, sort_keys=True).encode()
        identity_dir = (review.config.SCRATCH_DIR / "d5_translation" / "run03777"
                        / hashlib.sha256(key).hexdigest()[:20])
        work = identity_dir / "exec_1766800000000000000_abcdef123456" if generation else identity_dir
        work.mkdir(parents=True)
        frozen = work / "frozen.param"
        frozen.write_bytes(self.geometry.read_bytes())
        context = {"identity": identity, "conf": self.base / "native.conf",
                   "runlist": self.base / "native.yml", "binary": self.tracking,
                   "raw": self.roots["reference"]}
        manifest = {"identity": identity, "source_conf": str(context["conf"]),
                    "source_runlist": str(context["runlist"]), "binary": str(self.tracking),
                    "raw": str(self.roots["reference"]),
                    "files": {"DCGEO": {"source": str(self.geometry),
                        "source_sha256": driver.digest(self.geometry),
                        "frozen": str(frozen), "frozen_sha256": driver.digest(frozen)}}}
        manifest_path = work / "manifest.json"
        manifest_path.write_text(json.dumps(manifest))
        artifacts = [manifest_path, self.roots["d5"]]
        rows_by_name = {}
        for name in ("baseline_full", "probe0", "probe_minus", "probe_plus"):
            offset = (0.0 if name in ("baseline_full", "probe0") else
                      (3.0 if dominates and name == "probe_plus" else
                       1.0 if name == "probe_plus" else
                       1.0 if dominates and name == "probe_minus" else -1.0 if name == "probe_minus" else 0.0))
            rows = [{"det": det, "kind": kind, "plane": plane,
                     "mean_um": offset if kind == "D5Fit" else 0.0,
                     "error_um": 0.1, "sigma_um": 1.0, "entries": 100.0}
                    for det in ("BLC1a", "BLC1b", "BLC2a", "BLC2b")
                    for kind in ("LocalFit", "D5Fit", "D5Excl") for plane in range(8)]
            rows_by_name[name] = rows
            path = work / (name + ".metrics.json")
            path.write_text(json.dumps(rows))
            artifacts.append(path)
        response = {"predicted_benefit": False, "step_um": 5.0, "budget_s_before_um": 0.0}
        if not dominates:
            response = driver.solve_s(rows_by_name["probe0"], rows_by_name["probe_minus"],
                                      rows_by_name["probe_plus"], current_s_um=0.0)
        result = {"identity": identity, "policy": driver.POLICY, "run": self.run,
                  "particle": self.particle, "work": str(work), "probe_events": events,
                  "state": "checked_no_benefit_position_pending",
                  "accepted": False, "applied": False, "improved": False, "evaluated": True,
                  "baseline_position_passed": False, "weak_dy_suppressed": True,
                  "native_roots_unchanged_until_candidate_passes": True,
                  "response": response, "budget_s_total_um": 0.,
                  "artifacts": {str(p.resolve()): driver.digest(p) for p in artifacts}}
        result_path = work / "result.json"
        result_path.write_text(json.dumps(result))
        self.stack.enter_context(patch.object(driver, "source_context", return_value=context))
        self.stack.enter_context(patch.object(review, "_translation_driver", return_value=driver))
        self.reason = ("step d5_pass EXIT_CHECK (rc=3): write_blocked:d5_translation "
                       "checked_no_benefit_position_pending; QA " + str(work))
        return driver, context, work, result_path, manifest_path, frozen

    def test_pending_translation_wrapper_retains_original_reason_and_full_review(self):
        self.translation_fixture()
        evidence = self.build()
        self.assertEqual(evidence["reason"], self.reason)
        self.assertEqual(evidence["translation"]["state"], "checked_no_benefit_position_pending")
        self.assertTrue(review.valid(self.run, self.particle, evidence))
        self.assertFalse(evidence["automatic_eligible"])
        self.assertEqual(evidence["position"]["tolerance_mm"], .010)

    def test_pending_translation_payload_other_states_and_flags_fail_closed(self):
        _, _, _, result_path, _, _ = self.translation_fixture()
        original = json.loads(result_path.read_text())
        changes = [{"state": value} for value in (
            "prepared", "checked_no_benefit", "applied", "blocked_candidate_validation")]
        changes += [{"accepted": True}, {"applied": True}, {"improved": True},
                    {"evaluated": False}, {"baseline_position_passed": True},
                    {"response": {"predicted_benefit": True}},
                    {"response": {"predicted_benefit": False}},
                    {"budget_s_total_um": 6.}, {"run": self.run + 1}, {"particle": "Pi"}]
        for change in changes:
            with self.subTest(change=change):
                result_path.write_text(json.dumps({**original, **change}))
                with self.assertRaises(ValueError):
                    self.build()
        result_path.write_text(json.dumps(original))

    def test_pending_translation_result_artifacts_and_frozen_snapshot_are_pinned(self):
        _, _, work, result_path, manifest_path, frozen = self.translation_fixture()
        for path in (result_path, manifest_path, frozen, work / "probe0.metrics.json"):
            with self.subTest(path=path.name):
                evidence = self.build()
                original = path.read_bytes()
                path.write_bytes(original + b"\nchanged")
                self.assertFalse(review.valid(self.run, self.particle, evidence))
                path.write_bytes(original)

    def test_pending_translation_exec_generation_is_accepted_with_all_pins(self):
        self.translation_fixture(generation=True)
        evidence = self.build()
        self.assertEqual("checked_no_benefit_position_pending", evidence["translation"]["state"])
        self.assertTrue(review.valid(self.run, self.particle, evidence))

    def test_pending_translation_samefile_binary_alias_is_accepted_but_code_drift_is_not(self):
        driver, context, _, _, _, _ = self.translation_fixture(generation=True)
        alias = self.base / "binary_alias"
        alias.symlink_to(self.tracking)
        alias_context = {**context, "binary": alias,
                         "identity": {**context["identity"], "binary_path": str(alias)}}
        with patch.object(driver, "source_context", return_value=alias_context):
            self.assertTrue(review.valid(self.run, self.particle, self.build()))
        for field in ("algorithm", "metric_tool"):
            altered = {**context["identity"], field: "different-pinned-code"}
            with patch.object(driver, "source_context", return_value={**context, "identity": altered}), \
                 self.assertRaises(ValueError):
                review.build(self.run, self.particle, self.reason)

    def test_blocked_candidate_exception_is_bound_to_exact_3853_hold_and_execution(self):
        reason = ("step d5_pass EXIT_CHECK (rc=3): write_blocked:d5_translation "
                  "blocked_candidate_validation; QA "
                  "/group/had/sks/Users/sryuta/JPARC2025E72/scratch_root/d5_translation/"
                  "run03853/44d02bd4d6d55ca09d4a/"
                  "exec_1798424849448593767_4759f47f3018/candidate_qa.pdf")
        execution = {"execution_id": review.D5_3853_EXECUTION_ID,
                     "generation": review.D5_3853_GENERATION, "lane": "d5", "run": 3853}
        self.assertTrue(review.supports_reason(reason))
        for run, particle, hold_id, worker_execution in (
            (3777, "K", review.D5_3853_HOLD_ID, execution),
            (3853, "K", "different-hold", execution),
            (3853, "K", review.D5_3853_HOLD_ID,
             {**execution, "execution_id": "different-execution"}),
        ):
            with self.subTest(run=run, hold_id=hold_id, worker_execution=worker_execution), \
                    self.assertRaises(ValueError):
                review._blocked_candidate_3853_evidence(
                    run, particle, reason, self.roots["d5"], hold_id, worker_execution)

    def test_even_response_dominates_is_rejected_even_with_pending_state(self):
        self.translation_fixture(generation=True, dominates=True)
        with self.assertRaisesRegex(ValueError, "even response dominates"):
            self.build()

    def test_pending_translation_current_identity_and_canonical_path_are_required(self):
        driver, context, work, result_path, _, _ = self.translation_fixture()
        with patch.object(driver, "source_context", return_value={
            **context, "identity": {**context["identity"], "changed": True},
        }), self.assertRaises(ValueError):
            self.build()
        original = self.reason
        for path in (self.base, work.parent / "arbitrary"):
            self.reason = original.rsplit("; QA ", 1)[0] + "; QA " + str(path)
            with self.assertRaises(ValueError):
                self.build()
        self.reason = original

    def test_pending_translation_does_not_relax_position_or_dc_guards(self):
        self.translation_fixture()
        self.fit.write_text(self.fit.read_text().replace(
            "dy_b_err_mm 0.00915", "dy_b_err_mm 0"))
        with self.assertRaises(ValueError):
            self.build()

    def test_eligible_stable_and_explicitly_unconverged(self):
        evidence = self.build()
        self.assertEqual(evidence, self.build())
        self.assertEqual(evidence, json.loads(json.dumps(evidence, allow_nan=False)))
        self.assertTrue(review.valid(self.run, self.particle, evidence))
        self.assertFalse(evidence["converged"])
        self.assertFalse(evidence["automatic_eligible"])
        self.assertIn("位置基準未達", review.warning(evidence))
        self.assertIn("-10.540um", review.warning(evidence))
        self.assertFalse((self.folder / "d5_converged.txt").exists())

    def test_mutations_invalidate(self):
        for name in ("geometry", "tracking", "fit", "pos_journal", "dc_journal"):
            with self.subTest(name=name):
                path = getattr(self, name)
                before = path.read_bytes()
                evidence = self.build()
                path.write_bytes(before + b"\nchanged")
                self.assertFalse(review.valid(self.run, self.particle, evidence))
                path.write_bytes(before)

    def test_changed_decode_invalidates(self):
        evidence = self.build()
        self.roots["reference"].write_bytes(b"other input")
        self.assertFalse(review.valid(self.run, self.particle, evidence))
        with self.assertRaises(ValueError):
            self.build()

    def test_changed_sealed_qa_invalidates(self):
        evidence = self.build()
        data = json.loads(self.manifests[0].read_text())
        Path(data["outputs"][0]["path"]).write_bytes(b"changed")
        self.assertFalse(review.valid(self.run, self.particle, evidence))

    def test_stale_latest_qa_cannot_fall_back(self):
        data = json.loads(self.manifests[0].read_text())
        data["input_token"] = "old input"
        self.manifests[0].write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, "older decode"):
            self.build()

    def test_invalid_fit_and_updated_position_journal_rejected(self):
        for old, new in (("dy_b_fit_status 0", "dy_b_fit_status 1"),
                         ("dy_b_mm -0.01054", "dy_b_mm nan"),
                         ("dy_b_err_mm 0.00915", "dy_b_err_mm 0")):
            before = self.fit.read_text()
            self.fit.write_text(before.replace(old, new))
            with self.assertRaises(ValueError):
                self.build()
            self.fit.write_text(before)
        self.pos_journal.write_text(self.pos_journal.read_text().replace("settled", "written"))
        with self.assertRaises(ValueError):
            self.build()

    def test_dc_gaussian_criterion_not_relaxed(self):
        self.dc_means[1][1] = .005
        self.dc_output()
        with self.assertRaisesRegex(ValueError, "Gaussian corrections"):
            self.build()

    def test_missing_dc_plane_rejected(self):
        with uproot.update(self.roots["bcin"]) as output:
            del output["BLC1a_Track_Residual_plane0_K"]
        with self.assertRaises(ValueError):
            self.build()

    def test_unsupported_reason_or_forged_evidence_rejected(self):
        with self.assertRaises(ValueError):
            review.build(self.run, self.particle, "write failed")
        evidence = self.build()
        evidence["converged"] = True
        self.assertFalse(review.valid(self.run, self.particle, evidence))

    def test_real_input_guard_rejects_stale_params(self):
        # Exercise the production input guard separately from the synthetic
        # ROOT fixtures used to test receipt/QA bindings.
        with patch.object(review.input_check, "require_run_tree_identity"), patch.object(
                review.input_check, "stale_params", return_value=["USER: changed"]), patch.object(
                review, "_context", return_value=(self.geometry, self.base, {})), patch.object(
                review.dcgeo_scope, "snapshot", return_value={"BcIn": {}, "BcOut": {}}):
            with self.assertRaisesRegex(ValueError, "stale tracking parameters"):
                _REAL_INPUTS(self.run, self.particle, self.roots, self.geometry)

    def native_context(self):
        root = self.roots["d5"]
        conf = self.base / "native.conf"
        conf.write_text("USER: current")
        doc = {"WORKDIR": str(self.base), "RUN": {"run03777_K_d5": {"root": str(root), "conf": str(conf)}}}
        original, effective = self.base / "original.yml", self.base / "effective.yml"
        original.write_text(json.dumps(doc))
        effective.write_text(json.dumps(doc))
        manifest = root.parent / "_decode_attempt.json"
        manifest.write_text(json.dumps({"original_runlist": str(original),
            "effective_runlist": str(effective), "roots": [{"private": str(root),
            "published": str(root), "run_key": "run03777_K_d5"}]}))
        return root, conf, original, effective, manifest

    def test_context_uses_verified_native_runlists_without_global_scan(self):
        root, conf, original, effective, manifest = self.native_context()
        with patch.object(review.input_check, "_find_conf_context",
                          side_effect=AssertionError("global scan must not be needed")):
            actual_conf, workdir, pins = review._context(root)
        self.assertEqual(actual_conf, conf)
        self.assertEqual(workdir, self.base)
        self.assertEqual(pins["attempt"]["sha256"], review._sha(manifest))
        self.assertEqual(pins["effective_runlist"]["sha256"], review._sha(effective))

    def test_context_rechecks_runlist_hash_and_root_binding(self):
        root, conf, original, effective, manifest = self.native_context()
        old = review._context(root)[2]
        effective.write_text(effective.read_text() + "\n")
        self.assertNotEqual(review._context(root)[2], old)
        doc = json.loads(effective.read_text())
        doc["RUN"]["run03777_K_d5"]["root"] = str(self.roots["reference"])
        effective.write_text(json.dumps(doc))
        with self.assertRaisesRegex(ValueError, "ROOT binding mismatch"):
            review._context(root)

    def test_context_rejects_conf_remapping_and_missing_manifest_root(self):
        root, conf, original, effective, manifest = self.native_context()
        doc = json.loads(original.read_text())
        doc["RUN"]["run03777_K_d5"]["conf"] = str(self.tracking)
        original.write_text(json.dumps(doc))
        with self.assertRaisesRegex(ValueError, "conf context changed"):
            review._context(root)
        manifest.write_text(json.dumps({"roots": []}))
        with self.assertRaisesRegex(ValueError, "ROOT binding mismatch"):
            review._context(root)

    def test_layer_inputs_require_all_nonempty_planes(self):
        path = self.base / "layers.root"
        with uproot.recreate(path) as output:
            for detector in ("BLC1a", "BLC1b", "BLC2a", "BLC2b"):
                for kind in ("D5Fit", "D5Excl", "D5Pull"):
                    output[f"D5WireResi_{detector}_{kind}_vs_plane_K"] = (
                        np.ones((8, 2)), np.arange(9.), np.arange(3.))
        review._layer_inputs(path, "K")
        with uproot.update(path) as output:
            name = "D5WireResi_BLC1a_D5Excl_vs_plane_K"
            output[name] = (np.zeros((8, 2)), np.arange(9.), np.arange(3.))
        with self.assertRaisesRegex(ValueError, "empty D5 layer"):
            review._layer_inputs(path, "K")

    def test_missing_or_stale_bcout_normal_approval_rejected(self):
        with patch.object(review, "_approved_bcout", side_effect=ValueError("BcOut normal approval is stale")):
            with self.assertRaisesRegex(ValueError, "BcOut"):
                self.build()


if __name__ == "__main__":
    unittest.main()
