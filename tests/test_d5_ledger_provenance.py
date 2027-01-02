"""D5 downstream ledger provenance; all artifacts live in temporary fixtures."""
import copy
import hashlib
import json
import socket
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from common.lib import calib_approval as approval, calib_d5_provenance as provenance
from common.lib import config, qa_session, run_ledger


class D5LedgerProvenanceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.output = self.root / "output"
        self.folder = self.output / "calib/run00001"
        self.manifests = self.folder / "qa_manifests"
        self.manifests.mkdir(parents=True)
        for target, name in [(subprocess, "Popen"), (socket.socket, "connect")]:
            guard = patch.object(target, name, side_effect=AssertionError("external call"))
            guard.start()
            self.addCleanup(guard.stop)
        patcher = patch.object(config, "OUTPUT_DIR", self.output)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.geo = self.root / "DCGeomParam_run00001_K"
        self.geo.write_text("current D5 geometry\n")
        geo_sha = qa_session.file_sha256(self.geo)
        def geo_entry(value):
            return {"key": "DCGEO", "name": self.geo.name, "path": str(self.geo),
                    "missing": False, "sha": value,
                    "scope": {"chamber": "BcIn", "row_count": 16, "sha256": value}}
        self.old = {
            "plan": {"steps": [{"name": "dc_reso", "opts": {"bcin": True}}]},
            "steps": [{"index": 0, "step": "dc_reso", "rc": 0}],
            "families": ["dc"], "particle": "kaon", "suffix": "K",
            "params": [{"key": key, "name": key, "path": str(self.root / key),
                        "sha": key.lower(), "missing": False} for key in ("DCTDC", "DCDRFT")]
                      + [geo_entry("a" * 64)],
            "decodes": [{"key": "BcIn", "token": "old", "missing": False}],
            "qa_manifests": [
                {"family": "dc", "chamber": "bcin", "mode": "resi",
                 "manifest": "old_resi.json", "required": True, "checks_ok": True},
                {"family": "dc", "chamber": "bcin", "mode": "reso",
                 "manifest": "old_reso.json", "required": True, "final": True, "checks_ok": True}],
            "qa_final": [{"family": "dc", "mode": "reso", "chamber": "bcin"}],
            "missing": [], "unverified": [], "open_channel_flags": [],
        }
        self.current = copy.deepcopy(self.old)
        self.current["params"][-1] = geo_entry("b" * 64)
        self.current["decodes"][0]["token"] = "new"
        self.current["qa_manifests"][0].update(manifest="resi.json", input_token="new")
        self.current["qa_manifests"][1]["checks_ok"] = False
        self.current["missing"] = ["qa_input:dc:reso:bcin"]
        full_geo = {k: v for k, v in geo_entry(geo_sha).items() if k != "scope"}
        self.final = {
            "families": ["d5"], "particle": "kaon", "suffix": "K",
            "params": [full_geo], "missing": [], "unverified": [], "open_channel_flags": [],
            "qa_manifests": [{"family": "d5", "mode": "pos_review",
                              "manifest": "pos.json", "input_token": "d5-current",
                              "required": True, "final": True, "checks_ok": True,
                              "dcgeo_scope_equivalence": {
                                  "schema": 1, "input_token": "d5-current",
                                  "approved_raw_sha": geo_sha,
                                  "approved_raw_sha256": hashlib.sha256(self.geo.read_bytes()).hexdigest(),
                                  "scopes": {"BcIn": {"row_count": 16, "sha256": "b" * 64},
                                             "BcOut": {"row_count": 16, "sha256": "b" * 64}}}}],
        }
        self.bs = {"status": "approved", "rc": 0, "kind": "bcin",
                   "approval": {"subject": self.old, "subject_sha": approval.subject_sha(self.old),
                                "at": "2026-12-07T10:00:00Z", "via": "slack"}}
        self.ds = {"status": "approved", "rc": 0, "kind": "d5",
                   "approval": {"subject": self.final, "subject_sha": approval.subject_sha(self.final),
                                "at": "2026-12-07T13:00:00Z", "via": "slack"}}
        self.resi = self.make_manifest(
            "resi", "dc", "resi", "new", "2026-12-07T11:00:00Z",
            extra={"bcin": True, "fit_rc": 0, "dcgeo_scope": {
                "chambers": {"BcIn": {"row_count": 16, "sha256": "b" * 64},
                              "BcOut": {"row_count": 16, "sha256": "b" * 64}}}},
            params=[full_geo], written=[full_geo])
        self.pos = self.make_manifest(
            "pos", "d5", "pos_review", "d5-current", "2026-12-07T12:00:00Z",
            extra={"d5_pass": 2}, params=[full_geo])
        self.layer = self.make_manifest(
            "layer", "d5", "plane_resi_qa", "d5-current", "2026-12-07T12:00:01Z",
            extra={"d5_pass": 2}, params=[full_geo])
        self.live_scope = copy.deepcopy(self.final["qa_manifests"][0]["dcgeo_scope_equivalence"]["scopes"])
        self.progress = [
            {"lane": "d5", "step": "d5_align", "stage": "bcin_resi[pass=1]",
             "rc": 0, "status": "done", "at": "2026-12-07T11:00:02Z"},
            {"lane": "d5", "step": "d5_align", "stage": "pos[pass=2]",
             "rc": 0, "status": "done", "at": "2026-12-07T12:00:03Z"}]
        self.snapshot = {
            "consistent": True, "label": "処理完了・承認対象差分あり", "parent": None,
            "lanes": {
                "bcin": {"status": "approved", "label": "承認記録あり（版不一致）", "rc": 0,
                         "approval": "版不一致・要確認", "missing": self.current["missing"],
                         "unverified": [], "particle": "kaon", "scope": ["dc_reso"],
                         "step": "dc_reso", "completed_at": self.bs["approval"]["at"]},
                "d5": {"status": "approved", "label": "対象範囲の承認済み", "rc": 0,
                       "approval": "照合済み", "missing": [], "particle": "kaon",
                       "scope": ["d5_pass"], "step": "d5_pass",
                       "completed_at": self.ds["approval"]["at"]},
                "bcout": {"status": "approved", "label": "対象範囲の承認済み", "rc": 0,
                          "approval": "照合済み", "missing": [], "particle": "kaon"}},
        }
        self.save()

    def make_manifest(self, exec_id, family, mode, token, at, extra=None, params=None, written=None):
        pdf = self.manifests / (exec_id + ".pdf")
        pdf.write_bytes(b"%PDF isolated " + exec_id.encode())
        return {"run": 1, "exec_id": exec_id, "input_token": token, "started_at": at,
                "finished_at": at, "meta": {"family": family, "mode": mode,
                                           "particle": "kaon", **(extra or {})},
                "params": [{**row, "role": row.get("role", "fit_input")} for row in (params or [])],
                "params_written": [{**row, "role": row.get("role", "written")} for row in (written or [])],
                "outputs": [{"name": pdf.name, "path": str(pdf),
                             "sha": qa_session.file_sha256(pdf)}]}

    def save(self):
        for lane, state in (("bcin", self.bs), ("d5", self.ds)):
            path = self.folder / "lanes" / lane / "calib_dispatch_state.json"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(state))
        for name, man in (("resi", self.resi), ("pos", self.pos), ("layer", self.layer)):
            (self.manifests / (name + ".json")).write_text(json.dumps(man))
        (self.folder / "progress.jsonl").write_text(
            "".join(json.dumps(row) + "\n" for row in self.progress))
        self.snapshot["lanes"]["bcin"]["version"] = approval.subject_sha(self.current)
        self.snapshot["lanes"]["d5"]["version"] = approval.subject_sha(self.final)

    def builder(self, run, state):
        return copy.deepcopy(self.current if state["kind"] == "bcin" else self.final)

    def derive(self):
        self.save()
        from common.lib import dcgeo_scope
        with patch.object(dcgeo_scope, "snapshot", return_value=copy.deepcopy(self.live_scope)):
            return provenance.derive(1, self.snapshot, folder=self.folder, subject_builder=self.builder)

    def record(self, group=None):
        proof = self.derive()
        with patch.object(run_ledger.calib_d5_provenance, "derive", return_value=proof), \
             patch.object(run_ledger, "hodo_group_memberships", return_value={1: group} if group else {}):
            return run_ledger.build_ledger([], runs=[1], snapshotter=lambda run: copy.deepcopy(self.snapshot),
                                           now="2026-12-07T14:00:00Z")["runs"]["1"]

    def test_derived_view_is_transparent_and_does_not_mutate_raw_approval(self):
        original = copy.deepcopy(self.snapshot)
        proof = self.derive()
        self.assertIsNotNone(proof)
        original["lanes"]["bcin"]["version"] = self.snapshot["lanes"]["bcin"]["version"]
        original["lanes"]["d5"]["version"] = self.snapshot["lanes"]["d5"]["version"]
        self.assertFalse(proof["independent_current_bcin_approval"])
        self.assertEqual(["DCTDC", "DCDRFT", "DCGEO"], [p["key"] for p in proof["parameters"]])
        self.assertEqual(original, self.snapshot)
        self.assertFalse(approval.approval_subject_matches(self.bs["approval"], self.current))
        result = self.record()
        row = run_ledger.sheet_row(result)
        self.assertEqual(provenance.CHAIN_LABEL, row["較正状態"])
        self.assertTrue(row["BcIn"].startswith(provenance.BCIN_LABEL))
        self.assertIn("BcIn単独の再承認ではない", row["承認照合"])
        self.assertEqual("版不一致・要確認", result["snapshot"]["lanes"]["bcin"]["approval"])
        self.assertFalse(result["issues"])

    def test_only_verified_manual_d5_position_exception_is_annotated_in_sheet_row(self):
        result = self.record()
        row = result['display_snapshot']['lanes']['d5']
        row.update(status='approved', approval='照合済み', rc=3,
                   label='警告付き手動採用（D5位置基準未達）',
                   manual_acceptance_position={
                       'outside': [{'key': 'dy_b', 'value_um': -10.54}],
                       'tolerance_um': 10.0},
                   manual_acceptance_dc_medians=[
                       {'detector': 'BLC1a', 'name': 'U1', 'value_um': 5.21, 'tolerance_um': 5.0}],
                   particle='kaon', step='d5_pass')
        sheet_row = run_ledger.sheet_row(result)
        self.assertEqual(
            '警告付き承認（暫定・最終版ではありません）[K]｜'
            'D5位置ずれ10 µm超過：dy_b = −10.54 µm｜'
            'DC中央値±5 µm超過：BLC1a/U1 = +5.21 µm', sheet_row['D5'])

    def test_normal_translation_only_and_unapproved_d5_have_no_position_warning(self):
        cases = [
            {'status': 'approved', 'approval': '照合済み', 'rc': 0,
             'label': 'D5警告付き手動承認（平行移動QA確認）',
             'manual_acceptance_warning': '追加平行移動の評価結果です。'},
            {'status': 'approved', 'approval': '照合済み', 'rc': 0,
             'label': '対象範囲の承認済み'},
            {'status': 'awaiting_final_approval', 'approval': '未承認', 'rc': 3,
             'label': '警告付き手動採用（D5位置基準未達）',
             'manual_acceptance_position': {'outside': [{'key': 'dy_b', 'value_um': -12.3}]}},
            {'status': 'approved', 'approval': '検証不能・要確認', 'rc': 3,
             'label': '状態不整合・要確認',
             'manual_acceptance_position': {'outside': [{'key': 'dy_b', 'value_um': -12.3}]}},
        ]
        for lane in cases:
            with self.subTest(label=lane['label'], status=lane['status']):
                result = self.record()
                result['display_snapshot']['lanes']['d5'].update(
                    lane, particle='kaon', step='d5_pass')
                self.assertNotIn('D5位置ずれ10 µm超過', run_ledger.sheet_row(result)['D5'])

    def test_hodo_group_pending_is_never_completed_or_green(self):
        for status, text in [("running", "Hodo実行中"), ("awaiting_final_approval", "Hodo最終確認待ち")]:
            row = run_ledger.sheet_row(self.record({"raw_status": status, "status": text, "display": "group"}))
            self.assertTrue(row["較正状態"].startswith("処理完了・" + text))
            self.assertIn("DC・D5最終承認済み", row["較正状態"])
            self.assertFalse(row["較正状態"].startswith("較正完了"))

    def test_unrelated_active_or_failed_lane_remains_visible(self):
        for status, text in [("running", "実行中"), ("held", "保留"), ("failed", "失敗")]:
            self.snapshot["lanes"]["hodo"] = {
                "status": status, "label": text, "approval": "未承認", "rc": 1,
                "missing": [], "step": "hodo_t0"}
            row = run_ledger.sheet_row(self.record())
            self.assertIn(text, row["較正状態"])
            self.assertIn(text, row["Hodo"])
            self.assertFalse(row["較正状態"].startswith("較正完了"))

    def test_not_converged_resi_requires_later_successful_d5(self):
        self.resi["meta"]["fit_rc"] = 2
        self.final["qa_manifests"][0].pop("dcgeo_scope_equivalence")
        self.ds["approval"]["subject"] = self.final
        self.ds["approval"]["subject_sha"] = approval.subject_sha(self.final)
        self.resi["params"][0] = {**self.resi["params"][0], "sha": "1" * 16}
        self.progress[0].update(rc=2, status="done")
        proof = self.derive()
        self.assertIsNotNone(proof)
        self.assertEqual(2, proof["bcin_resi_fit_rc"])
        self.assertEqual(2, self.resi["meta"]["fit_rc"])
        self.progress.pop()
        self.assertIsNone(self.derive())

    def test_exact_written_d5_raw_is_stable_across_tpc_scope_proof_presence(self):
        proof = self.final["qa_manifests"][0]["dcgeo_scope_equivalence"]
        self.resi["params"][0] = {**self.resi["params"][0], "sha": "1" * 16}
        self.resi["params_written"][0] = {
            **self.resi["params_written"][0], "sha": proof["approved_raw_sha"]}
        self.assertIsNotNone(self.derive())

        self.final["qa_manifests"][0].pop("dcgeo_scope_equivalence")
        self.ds["approval"]["subject"] = self.final
        self.ds["approval"]["subject_sha"] = approval.subject_sha(self.final)
        self.assertIsNotNone(self.derive())

    def test_resi_output_offscope_raw_change_requires_both_bcl_scopes(self):
        proof = self.final["qa_manifests"][0]["dcgeo_scope_equivalence"]
        self.resi["params"][0] = {
            **self.resi["params"][0], "sha": proof["approved_raw_sha"]}
        self.resi["params_written"][0] = {
            **self.resi["params_written"][0], "sha": "2" * 16}
        self.assertIsNotNone(self.derive())

        self.live_scope["BcOut"]["sha256"] = "f" * 64
        self.assertIsNone(self.derive())
        self.live_scope["BcOut"]["sha256"] = proof["scopes"]["BcOut"]["sha256"]

        self.resi["params"][0] = {**self.resi["params"][0], "sha": "3" * 16}
        self.assertIsNone(self.derive())

    def test_present_invalid_written_pins_never_fall_back_to_input(self):
        proof = self.final["qa_manifests"][0]["dcgeo_scope_equivalence"]
        self.resi["params"][0] = {
            **self.resi["params"][0], "sha": proof["approved_raw_sha"]}
        for rows in (
            [{**self.resi["params_written"][0], "sha": "invalid"}],
            [self.resi["params_written"][0], self.resi["params_written"][0]],
            [{**self.resi["params_written"][0], "name": "wrong-name"}],
        ):
            with self.subTest(rows=rows):
                self.resi["params_written"] = rows
                self.assertIsNone(self.derive())

    def test_absent_written_field_keeps_legacy_exact_pin_path(self):
        proof = self.final["qa_manifests"][0]["dcgeo_scope_equivalence"]
        self.resi["params"][0] = {
            **self.resi["params"][0], "sha": proof["approved_raw_sha"]}
        self.resi.pop("params_written")
        self.assertIsNotNone(self.derive())

    def test_resi_progress_accepts_both_known_stage_names_only(self):
        self.resi["meta"]["fit_rc"] = 2
        self.progress[0].update(rc=2, status="running", stage="resi[pass=3]")
        self.assertIsNotNone(self.derive())

        self.progress[0]["stage"] = "resi_fit[pass=3]"
        self.assertIsNone(self.derive())

        self.progress[0].update(stage="resi[pass=3]", status="stopped")
        self.assertIsNone(self.derive())

        self.progress[0].update(stage="resi[pass=3]", status="running")
        self.resi["meta"]["bcin"] = False
        self.assertIsNone(self.derive())
        self.resi["meta"]["bcin"] = True

        self.progress[0]["at"] = "2026-12-07T12:00:01Z"
        self.assertIsNone(self.derive())


    def test_retained_failed_resi_requires_identical_pins_and_later_approved_d5(self):
        self.resi["meta"]["fit_rc"] = 1
        self.progress[0].update(rc=1, status="stopped")
        self.assertIsNotNone(self.derive())

        self.resi["params_written"][0] = {**self.resi["params_written"][0], "sha": "2" * 16}
        self.assertIsNone(self.derive())

        self.resi["params_written"][0] = copy.deepcopy(self.resi["params"][0])
        self.ds["approval"]["via"] = "automatic"
        self.assertIsNone(self.derive())

    def test_failed_or_check_resi_fit_is_rejected_without_retained_failure_join(self):
        for rc in (1, 3, 4):
            with self.subTest(rc=rc):
                self.resi["meta"]["fit_rc"] = rc
                self.progress[0].update(rc=rc, status="done")
                self.assertIsNone(self.derive())

    def test_changed_initial_parameters_plan_or_particle_refuse(self):
        for change in [
            lambda: self.current["params"][0].update(sha="changed"),
            lambda: self.current["params"][1].update(sha="changed"),
            lambda: self.current["plan"].update(max_iter=999),
            lambda: self.current.update(particle="pion"),
        ]:
            with self.subTest(change=change):
                initial = copy.deepcopy(self.current)
                change()
                self.assertIsNone(self.derive())
                self.current = initial

    def test_broken_approval_identity_or_time_order_refuses(self):
        self.bs["approval"]["subject_sha"] = "tampered"
        self.assertIsNone(self.derive())
        self.bs["approval"]["subject_sha"] = approval.subject_sha(self.old)
        self.ds["approval"]["at"] = "2026-12-07T09:00:00Z"
        self.assertIsNone(self.derive())

    def test_current_d5_or_geometry_change_refuses(self):
        self.final["params"][0]["sha"] = "changed"
        self.assertIsNone(self.derive())
        self.final["params"][0]["sha"] = qa_session.file_sha256(self.geo)
        self.geo.write_text("unreviewed geometry\n")
        self.assertIsNone(self.derive())

    def test_wrong_decode_or_unrelated_missing_is_not_hidden(self):
        self.resi["input_token"] = "unrelated decode"
        self.assertIsNone(self.derive())
        self.resi["input_token"] = "new"
        self.current["missing"].append("qa_sealed:dc:drift:bcin")
        self.snapshot["lanes"]["bcin"]["missing"] = self.current["missing"]
        self.assertIsNone(self.derive())
        row = self.record()
        self.assertTrue(row["issues"])
        self.assertIn("版不一致", run_ledger.sheet_row(row)["承認照合"])

    def test_changed_reso_book_is_not_treated_as_old_qa(self):
        self.current["qa_manifests"][1]["manifest"] = "another_reso.json"
        self.assertIsNone(self.derive())

    def test_same_geometry_noop_resi_after_pos_qa_needs_native_recheck_chain(self):
        self.resi["finished_at"] = "2026-12-07T12:00:02Z"
        self.progress = [
            {"lane": "d5", "step": "d5_align_verify", "stage": "resi[pass=1]",
             "rc": 0, "status": "done", "at": "2026-12-07T12:00:03Z"},
            {"lane": "d5", "step": "d5_align", "stage": "bcin_verify[pass=2]",
             "rc": 0, "status": "done", "at": "2026-12-07T12:00:03Z"},
            {"lane": "d5", "step": "d5_align", "stage": "pos[pass=2]",
             "rc": 0, "status": "done", "at": "2026-12-07T12:00:04Z"},
        ]
        proof = self.derive()
        self.assertIsNotNone(proof)
        self.assertTrue(proof["same_geometry_noop_resi_rechecked"])
        self.assertEqual("layer", proof["d5_layer_exec_id"])

    def test_same_geometry_recheck_rejects_changed_pin_rc_or_missing_native_stage(self):
        valid_progress = [
            {"lane": "d5", "step": "d5_align_verify", "stage": "resi[pass=1]",
             "rc": 0, "status": "done", "at": "2026-12-07T12:00:03Z"},
            {"lane": "d5", "step": "d5_align", "stage": "bcin_verify[pass=2]",
             "rc": 0, "status": "done", "at": "2026-12-07T12:00:03Z"},
            {"lane": "d5", "step": "d5_align", "stage": "pos[pass=2]",
             "rc": 0, "status": "done", "at": "2026-12-07T12:00:04Z"},
        ]
        self.resi["finished_at"] = "2026-12-07T12:00:02Z"
        self.progress = copy.deepcopy(valid_progress)
        self.resi["params_written"][0]["sha"] = "c" * 64
        self.assertIsNone(self.derive())

        self.resi["params_written"][0] = copy.deepcopy(self.resi["params"][0])
        self.resi["meta"]["fit_rc"] = 2
        self.assertIsNone(self.derive())
        self.resi["meta"]["fit_rc"] = 0

        variants = []
        missing_verify = copy.deepcopy(valid_progress)
        missing_verify.pop(0)
        variants.append(missing_verify)
        failed_bcin = copy.deepcopy(valid_progress)
        failed_bcin[1].update(rc=1, status="stopped")
        variants.append(failed_bcin)
        wrong_pass = copy.deepcopy(valid_progress)
        wrong_pass[1]["stage"] = "bcin_verify[pass=1]"
        variants.append(wrong_pass)
        missing_pos = copy.deepcopy(valid_progress)
        missing_pos.pop()
        variants.append(missing_pos)
        for progress in variants:
            with self.subTest(progress=progress):
                self.progress = progress
                self.assertIsNone(self.derive())

    def test_duplicate_same_input_layer_qa_uses_latest_sealed_record(self):
        full_geo = {k: v for k, v in self.final["params"][0].items() if k != "scope"}
        duplicate = self.make_manifest(
            "layer-later", "d5", "plane_resi_qa", "d5-current",
            "2026-12-07T12:30:00Z", extra={"d5_pass": 2}, params=[full_geo],
        )
        (self.manifests / "layer-later.json").write_text(json.dumps(duplicate))
        self.progress[-1]["at"] = "2026-12-07T12:30:02Z"
        proof = self.derive()
        self.assertIsNotNone(proof)
        self.assertEqual("layer-later", proof["d5_layer_exec_id"])

    def test_missing_or_corrupt_layer_qa_refuses(self):
        pdf = Path(self.layer["outputs"][0]["path"])
        pdf.write_bytes(b"corrupt")
        self.assertIsNone(self.derive())

    def test_missing_progress_and_later_failures_refuse(self):
        original = copy.deepcopy(self.progress)
        self.progress = self.progress[1:]
        self.assertIsNone(self.derive())
        self.progress = original + [{"lane": "d5", "step": "d5_pass", "rc": 1,
                                     "at": "2026-12-07T14:00:00Z", "status": "stopped"}]
        self.assertIsNone(self.derive())

    def test_active_d5_and_current_bcin_reapproval_do_not_use_fallback(self):
        self.snapshot["lanes"]["d5"]["status"] = "running"
        self.assertIsNone(self.derive())
        self.snapshot["lanes"]["d5"]["status"] = "approved"
        self.snapshot["lanes"]["bcin"]["approval"] = "照合済み"
        self.assertIsNone(self.derive())

    def test_inconsistent_snapshot_or_unverified_scope_refuses(self):
        self.snapshot["consistent"] = False
        self.assertIsNone(self.derive())
        self.snapshot["consistent"] = True
        self.snapshot["lanes"]["bcin"]["unverified"] = [0]
        self.assertIsNone(self.derive())


    def test_unsigned_layer_output_and_missing_bcout_do_not_complete(self):
        self.layer["outputs"][0].pop("sha")
        self.assertIsNone(self.derive())
        self.layer["outputs"][0]["sha"] = qa_session.file_sha256(Path(self.layer["outputs"][0]["path"]))
        del self.snapshot["lanes"]["bcout"]
        proof = self.derive()
        self.assertIsNotNone(proof)
        view = provenance.display_view(self.snapshot, proof)
        self.assertTrue(view["label"].startswith("未確認"))

    def test_running_parent_prevents_overall_completion(self):
        self.snapshot["parent"] = {"status": "running", "label": "実行中", "approval": "未承認"}
        row = run_ledger.sheet_row(self.record())
        self.assertIn("実行中", row["較正状態"])
        self.assertFalse(row["較正状態"].startswith("較正完了"))

    def test_active_coordinator_old_bcin_warning_is_only_a_duplicate_heading(self):
        self.coordinator()
        self.snapshot["parent"].update(status="running", process_complete=False, rc=1)
        self.snapshot["lanes"]["hodo"] = {
            "status": "running", "approval": "未承認", "missing": [], "label": "実行中"}
        original = copy.deepcopy(self.snapshot)
        row = run_ledger.sheet_row(self.record())
        self.assertIn("実行中", row["較正状態"])
        self.assertNotIn("承認対象差分", row["較正状態"])
        self.assertFalse(row["較正状態"].startswith("較正完了"))
        self.assertEqual(original, self.snapshot)
        # The native approval check and its raw evidence are unchanged.
        self.assertEqual(["qa_input:dc:reso:bcin"], self.snapshot["parent"]["missing"])
        self.assertEqual("未承認", self.snapshot["parent"]["approval"])

    def test_active_coordinator_other_warnings_and_changed_pins_remain(self):
        self.coordinator()
        self.snapshot["parent"].update(status="running", process_complete=False)
        original = copy.deepcopy(self.snapshot)
        for mutation in (
            lambda: self.snapshot["parent"]["missing"].append("qa_sealed:hodo:t0"),
            lambda: self.snapshot["parent"]["parameters"][0].update(sha="changed"),
            lambda: self.snapshot["parent"].update(unverified=[0]),
            lambda: self.snapshot["parent"].update(error="worker failed"),
            lambda: self.snapshot["parent"].update(parameters=[]),
            lambda: self.snapshot["lanes"]["hodo"].update(missing=["decode:Hodo"]),
        ):
            self.snapshot = copy.deepcopy(original)
            self.snapshot["lanes"]["hodo"] = {
                "status": "running", "approval": "未承認", "missing": [], "label": "実行中"}
            mutation()
            with self.subTest(mutation=mutation):
                view = provenance.display_view(self.snapshot, self.derive())
                self.assertIn("承認対象差分", view["label"])

    def test_nonhuman_initial_approval_and_unverified_d5_refuse(self):
        self.bs["approval"]["via"] = "auto"
        self.assertIsNone(self.derive())
        self.bs["approval"]["via"] = "slack"
        self.final["unverified"] = [0]
        self.assertIsNone(self.derive())

    def test_manifest_pins_are_reproducible_and_cover_all_qa(self):
        proof = self.derive()
        self.assertEqual(["resi", "pos_review", "plane_resi_qa"],
                         [m["mode"] for m in proof["manifest_pins"]])
        self.assertEqual(proof, self.derive())


    def coordinator(self):
        proof = self.derive()
        self.snapshot["parent"] = {
            "status": "done", "raw_status": "done", "rc": 0, "label": "較正完了",
            "approval": "未承認", "missing": ["qa_input:dc:reso:bcin"],
            "unverified": [], "process_complete": True, "parameters": proof["parameters"],
            "updated_at": "2026-12-07T13:00:01Z"}
        (self.folder / "calib_dispatch_state.json").write_text(json.dumps({
            "mode": "lane_coordinator", "status": "done", "rc": 0, "unverified": [],
            "updated_at": self.snapshot["parent"]["updated_at"],
            "plan": {"steps": [{"name": "d5_pass", "opts": {"pass": 2}}]}}))

    def test_completed_coordinator_accepts_current_dcgeo_hash_with_verified_d5_scope(self):
        self.coordinator()
        proof = self.derive()
        parent = self.snapshot["parent"]
        current_geo = next(row for row in parent["parameters"] if row["key"] == "DCGEO")
        current_geo["sha"] = qa_session.file_sha256(Path(current_geo["path"]))
        proof["parameters"][-1]["sha"] = "f" * 16
        with patch.object(run_ledger.calib_d5_provenance, "derive", return_value=proof), \
             patch.object(run_ledger, "hodo_group_memberships", return_value={}), \
             patch("common.lib.dcgeo_scope.snapshot",
                   return_value=proof["d5_dcgeo_scope_equivalence"]["scopes"]):
            ledger = run_ledger.build_ledger([], runs=[1],
                snapshotter=lambda _run: copy.deepcopy(self.snapshot), now="2026-12-07T14:00:00Z")
        result = ledger["runs"]["1"]
        self.assertFalse(result["issues"])
        self.assertEqual("", run_ledger.sheet_row(result)["要確認"])
        self.assertIn("親は承認対象外", run_ledger.sheet_row(result)["承認照合"])

    def test_completed_coordinator_does_not_hide_changed_scope_or_unknown_parent_missing(self):
        self.coordinator()
        proof = self.derive()
        proof["parameters"][-1]["sha"] = "f" * 16
        altered = copy.deepcopy(proof["d5_dcgeo_scope_equivalence"]["scopes"])
        altered["BcIn"]["sha256"] = "e" * 64
        with patch.object(run_ledger.calib_d5_provenance, "derive", return_value=proof), \
             patch.object(run_ledger, "hodo_group_memberships", return_value={}), \
             patch("common.lib.dcgeo_scope.snapshot", return_value=altered):
            ledger = run_ledger.build_ledger([], runs=[1],
                snapshotter=lambda _run: copy.deepcopy(self.snapshot), now="2026-12-07T14:00:00Z")
        self.assertIn("parent: QA/対象の未確認あり", ledger["runs"]["1"]["issues"])

        self.snapshot["parent"]["missing"].append("decode:D5")
        with patch.object(run_ledger.calib_d5_provenance, "derive", return_value=proof), \
             patch.object(run_ledger, "hodo_group_memberships", return_value={}), \
             patch("common.lib.dcgeo_scope.snapshot",
                   return_value=proof["d5_dcgeo_scope_equivalence"]["scopes"]):
            ledger = run_ledger.build_ledger([], runs=[1],
                snapshotter=lambda _run: copy.deepcopy(self.snapshot), now="2026-12-07T14:00:00Z")
        self.assertIn("parent: QA/対象の未確認あり", ledger["runs"]["1"]["issues"])

    def test_completed_coordinator_duplicate_is_contextual_not_an_approval(self):
        self.coordinator()
        result = self.record()
        row = run_ledger.sheet_row(result)
        self.assertEqual(provenance.CHAIN_LABEL, row["較正状態"])
        self.assertEqual("", row["要確認"])
        self.assertIn("親は承認対象外", row["承認照合"])
        self.assertEqual(["qa_input:dc:reso:bcin"], result["snapshot"]["parent"]["missing"])
        self.assertEqual("未承認", result["snapshot"]["parent"]["approval"])

    def test_coordinator_unrelated_missing_or_pin_change_remains_warning(self):
        self.coordinator()
        self.snapshot["parent"]["missing"].append("qa_sealed:hodo:t0")
        result = self.record()
        row = run_ledger.sheet_row(result)
        self.assertIn("parent: QA/対象の未確認あり", row["要確認"])
        self.assertTrue(row["較正状態"].startswith("処理完了・QA"))
        self.snapshot["parent"]["missing"] = ["qa_input:dc:reso:bcin"]
        self.snapshot["parent"]["parameters"][-1]["sha"] = "wrong"
        result = self.record()
        self.assertIn("parent: QA/対象の未確認あり", run_ledger.sheet_row(result)["要確認"])

    def test_subject_change_while_reading_refuses(self):
        calls = []
        def changing(run, state):
            result = self.builder(run, state)
            calls.append(1)
            if len(calls) >= 3:
                result["changed_while_reading"] = True
            return result
        self.save()
        self.assertIsNone(provenance.derive(
            1, self.snapshot, folder=self.folder, subject_builder=changing))


if __name__ == "__main__":
    unittest.main()
