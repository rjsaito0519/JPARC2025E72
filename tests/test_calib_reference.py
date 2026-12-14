"""Short runs can reference approved calibrations without inventing a fit approval."""
from contextlib import nullcontext
import copy
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import yaml
import test_phc_adaptive as fixture
from common.lib import calib_reference, calib_reference as ref, calib_approval, calib_snapshot, config, hodo_group, run_ledger
from common.lib.calib_state_io import write_json


class CalibrationReferenceTests(unittest.TestCase):
    def setUp(self):
        fixture.AdaptivePhcTests.setUp(self)
        self.analyzer = self.root / "analyzer"
        patcher = patch.object(config, "ANALYZER_DIR", self.analyzer)
        patcher.start()
        self.addCleanup(patcher.stop)
        patcher = patch.object(ref.hodo_group, "group_for_run", return_value=None)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.subject = {"particle": "kaon", "families": ["dc", "d5"],
                        "params": [{"key": "DCGEO", "sha": "a" * 64}],
                        "missing": [], "unverified": [], "open_channel_flags": []}
        patcher = patch.object(calib_approval, "build_subject", side_effect=lambda *a: copy.deepcopy(self.subject))
        patcher.start()
        self.addCleanup(patcher.stop)
        self.source_paths = []
        for key, name in {"DCTDC": "DCTdcParam_run02208_K",
                          "DCDRFT": "DCDriftParam_run02208_K.root",
                          "DCGEO": "DCGeomParam_run02208_K",
                          "TM": "D5TransferMatrix_run02208"}.items():
            path = config.PARAM_DIR / key / config.SUB_DIR / name
            path.parent.mkdir(parents=True, exist_ok=True)
            if key == "DCGEO":
                path.write_text(
                    "4001 BLC1a-U1 0 0 0 0 0 0 0 0 0 0 0\n"
                    "4002 BLC2a-U1 0 0 0 0 0 0 0 0 0 0 0\n"
                    "4003 HypTPC-U1 0 0 0 0 0 0 0 0 0 0 0\n"
                )
            else:
                path.write_bytes(("source-"+key).encode())
            self.source_paths.append(path)
        self.user = config.PARAM_DIR / "USER" / config.SUB_DIR / "UserParam_run02209"
        self.user.parent.mkdir(parents=True)
        self.user.write_text("target user settings")
        self.approve_source()
        self.doc = ref.write_plan(2209, 2208, particle="kaon", momentum=0.735)

    def approve_source(self):
        for lane in ref.LANES:
            state = {"status": "approved", "finished": True, "rc": 0,
                     "approval": {"via": "slack", "at": "2026-01-01T00:00:00Z",
                                  "subject": copy.deepcopy(self.subject),
                                  "subject_sha": calib_approval.subject_sha(self.subject)}}
            path = config.OUTPUT_DIR / "calib/run02208/lanes" / lane / "calib_dispatch_state.json"
            write_json(path, state)

    def create(self, flag, run, suffix, **opts):
        lane = flag.removeprefix("--")
        self.assertEqual(2209, run)
        self.assertEqual(2208, opts["ref"])
        conf = self.analyzer / "param/conf/e72" / f"reference_{lane}.conf"
        conf.parent.mkdir(parents=True, exist_ok=True)
        rows = [f"{key}: {path}\n" for key, path in zip(("DCTDC", "DCDRFT", "DCGEO"), self.source_paths[:3])]
        rows += [f"USER: {self.user}\n"]
        if lane == "d5":
            self.assertEqual(0.735, opts["mom"])
            rows += [f"D5MTX: {self.source_paths[3].with_name('D5TransferMatrix_run02209')}\n"]
        conf.write_text("".join(rows))
        runlist = self.analyzer / "runmanager/runlist" / config.SUB_DIR / f"{lane}_run02209.yml"
        runlist.parent.mkdir(parents=True, exist_ok=True)
        ref.yaml.safe_dump({"RUN": {f"run02209_{suffix}": {"conf": str(conf)}}}, runlist.open("w"))
        return conf

    def prepare(self, creator=None):
        with patch.object(ref.calib_runlist, "run_create_runlist", side_effect=creator or self.create) as make:
            result = ref.prepare(2209)
        return result, make

    def test_plan_has_no_parameter_writes_or_fake_approval(self):
        states = ref.snapshot_lanes(2209, ref.record_path(2209).parent)
        self.assertEqual(set(ref.LANES), set(states))
        self.assertTrue(all(s["status"] == "pending" for s in states.values()))
        self.assertFalse(list((config.OUTPUT_DIR/"calib/run02209/lanes").glob("*")))

    def test_preparation_preserves_source_and_uses_explicit_reference_for_all_lanes(self):
        before = {str(p): p.read_bytes() for p in self.source_paths}
        record, calls = self.prepare()
        self.assertEqual("prepared", record["status"])
        self.assertEqual(3, calls.call_count)
        self.assertEqual(before, {str(p): p.read_bytes() for p in self.source_paths})
        target = self.source_paths[3].with_name("D5TransferMatrix_run02209")
        self.assertEqual(self.source_paths[3].read_bytes(), target.read_bytes())
        self.assertFalse(list((config.OUTPUT_DIR/"calib/run02209/lanes").glob("*")))

    def test_reference_requires_target_userparam_for_every_lane(self):
        def wrong_user(flag, run, suffix, **opts):
            conf = self.create(flag, run, suffix, **opts)
            conf.write_text(conf.read_text().replace(str(self.user), "/unapproved/source/UserParam"))
        with self.assertRaisesRegex(ValueError, "target UserParam"):
            self.prepare(wrong_user)
        self.assertEqual("planned", json.loads(ref.record_path(2209).read_text())["status"])

    def test_unapproved_source_cannot_generate_reference_configs(self):
        path = config.OUTPUT_DIR/"calib/run02208/lanes/bcin/calib_dispatch_state.json"
        state = json.loads(path.read_text())
        state["status"] = "awaiting_final_approval"
        write_json(path, state)
        with patch.object(ref.calib_runlist, "run_create_runlist") as make:
            with self.assertRaisesRegex(ValueError, "manual approval"):
                ref.prepare(2209)
        make.assert_not_called()

    def test_changed_source_qa_is_rejected(self):
        self.subject["missing"] = ["qa_input:dc:reso:bcin"]
        with self.assertRaisesRegex(ValueError, "not current"):
            self.prepare()

    def test_stale_source_approval_is_rejected(self):
        self.subject["revision"] = "changed"
        with self.assertRaisesRegex(ValueError, "approval differs"):
            self.prepare()

    def test_active_source_lane_blocks_configuration(self):
        path = config.OUTPUT_DIR/"calib/run02208/lanes/hodo/calib_dispatch_state.json"
        write_json(path, {"status": "running"})
        with self.assertRaisesRegex(ValueError, "active"):
            self.prepare()

    def test_existing_independent_target_is_never_replaced(self):
        path = config.OUTPUT_DIR/"calib/run02209/lanes/bcin/calib_dispatch_state.json"
        write_json(path, {"status": "running", "step": "dc_t0"})
        before = path.read_bytes()
        with self.assertRaisesRegex(ValueError, "own calibration"):
            self.prepare()
        self.assertEqual(before, path.read_bytes())

    def test_existing_different_matrix_is_not_overwritten(self):
        target = self.source_paths[3].with_name("D5TransferMatrix_run02209")
        target.write_bytes(b"independently tuned")
        with self.assertRaisesRegex(ValueError, "matrix differs"):
            self.prepare()
        self.assertEqual(b"independently tuned", target.read_bytes())

    def test_template_fallback_does_not_become_a_prepared_reference(self):
        def fallback(flag, run, suffix, **opts):
            conf = self.create(flag, run, suffix, **opts)
            text = conf.read_text().replace(str(self.source_paths[2]), "/unapproved/example")
            conf.write_text(text)
        with self.assertRaisesRegex(ValueError, "fell back"):
            self.prepare(fallback)
        self.assertEqual("planned", json.loads(ref.record_path(2209).read_text())["status"])

    def test_prepared_reference_is_labelled_as_borrowed_values(self):
        self.prepare()
        entries = ref.snapshot_lanes(2209, ref.record_path(2209).parent)
        self.assertTrue(all(s["status"] == "approved" for s in entries.values()))
        self.assertTrue(all("参照" in s["label"] and "02208" in s["label"] for s in entries.values()))
        self.assertTrue(all(s["raw_status"] == "reference" for s in entries.values()))

    def test_new_valid_source_approval_requires_reference_reverification(self):
        self.prepare()
        self.subject["revision"] = "new valid source"
        self.approve_source()
        entries = ref.snapshot_lanes(2209, ref.record_path(2209).parent)
        self.assertTrue(all("要確認" in s["approval"] for s in entries.values()))

    def test_changed_conf_or_parameter_invalidates_reference(self):
        record, _ = self.prepare()
        conf = next(r for r in record["artifacts"] if r["path"].endswith(".conf"))
        fixture.Path(conf["path"]).write_text("changed")
        entries = ref.snapshot_lanes(2209, ref.record_path(2209).parent)
        self.assertTrue(all("要確認" in s["approval"] for s in entries.values()))

    def test_off_scope_dcgeo_change_preserves_approval_pins_and_prepared_snapshot(self):
        record, _ = self.prepare()
        old_pins = dict(record["source_subjects"])
        geometry = self.source_paths[2]
        text = geometry.read_text()
        geometry.write_text(text.replace("4003 HypTPC-U1 0", "4003 HypTPC-U1 -0.654"))
        self.assertEqual(old_pins, ref.source_subjects(self.doc))
        text = geometry.read_text()
        geometry.write_text(text.replace("4003 HypTPC-U1 -0.654", "4003 HypTPC-U1 -1.308"))
        self.assertEqual(old_pins, ref.source_subjects(self.doc))
        old_artifacts = copy.deepcopy(record["artifacts"])
        record, _ = self.prepare()
        self.assertEqual(old_pins, record["source_subjects"])
        self.assertEqual(old_artifacts, record["reconciliation_history"][-1]["artifacts"])
        self.assertTrue(any(row.get("dcgeo_scope") for row in record["artifacts"]))
        states = ref.snapshot_lanes(2209, ref.record_path(2209).parent)
        self.assertTrue(all(row["approval"] == "照合済み" for row in states.values()))
        self.assertTrue(all(row["process_complete"] for row in states.values()))

    def test_relevant_dcgeo_change_invalidates_prepared_snapshot(self):
        self.prepare()
        geometry = self.source_paths[2]
        text = geometry.read_text()
        geometry.write_text(text.replace("4001 BLC1a-U1 0", "4001 BLC1a-U1 1"))
        states = ref.snapshot_lanes(2209, ref.record_path(2209).parent)
        self.assertTrue(all("要確認" in row["approval"] for row in states.values()))

    def test_corrupt_reference_does_not_crash_snapshot(self):
        ref.record_path(2209).write_text("{")
        snapshot = calib_snapshot.snapshot_run(2209)
        self.assertTrue(snapshot["consistent"])
        self.assertTrue(all(s["status"] == "unknown" for s in snapshot["lanes"].values()))

    def test_actual_target_lane_state_takes_precedence(self):
        path = config.OUTPUT_DIR/"calib/run02209/lanes/bcin/calib_dispatch_state.json"
        write_json(path, {"status": "running", "step": "dc_t0"})
        snap = calib_snapshot.snapshot_run(2209)
        self.assertEqual("running", snap["lanes"]["bcin"]["status"])

    def test_ledger_records_reference_use_separately_from_own_fit_approval(self):
        self.prepare()
        with patch.object(run_ledger, "hodo_group_memberships", return_value={}):
            ledger = run_ledger.build_ledger([], runs=[2209])
        records = ledger["runs"]["2209"]["completion_records"]
        self.assertTrue(all(row["status"] == "参照値使用" for row in records.values()))

    def test_incomplete_artifact_record_is_not_verified(self):
        self.prepare()
        path = ref.record_path(2209)
        document = json.loads(path.read_text())
        document["artifacts"] = [row for row in document["artifacts"] if not row["path"].endswith(".conf")]
        write_json(path, document)
        states = ref.snapshot_lanes(2209, path.parent)
        self.assertTrue(all("要確認" in row["approval"] for row in states.values()))

    def test_rehashed_config_cannot_point_to_template_parameters(self):
        self.prepare()
        path = ref.record_path(2209)
        document = json.loads(path.read_text())
        row = next(row for row in document["artifacts"] if row["path"].endswith(".conf"))
        conf = fixture.Path(row["path"])
        conf.write_text(conf.read_text().replace(str(self.source_paths[2]), "/unapproved/example"))
        row["sha"] = ref.qa_session.file_sha256(conf)
        write_json(path, document)
        states = ref.snapshot_lanes(2209, path.parent)
        self.assertTrue(all("要確認" in row["approval"] for row in states.values()))

    def test_snapshot_is_read_only(self):
        self.prepare()
        before = ref.record_path(2209).read_bytes()
        calib_snapshot.snapshot_run(2209)
        self.assertEqual(before, ref.record_path(2209).read_bytes())



class HodoGroupReferenceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.analyzer = self.root / "analyzer"
        self.output = self.root / "output"
        self.params = self.analyzer / "param"
        for name, value in (("ANALYZER_DIR", self.analyzer), ("OUTPUT_DIR", self.output),
                            ("PARAM_DIR", self.params), ("SUB_DIR", "e72")):
            self.enterContext(patch.object(config, name, value))

    def approved_group_fixture(self):
        config_dir = self.root / "calibration/caliblist"
        config_dir.mkdir(parents=True)
        group_path = config_dir / "member_group.yml"
        group_path.write_text(
            "DEFAULT:\n  note: ignored by Hodo scope\n"
            "HODO_GROUP:\n  runs: [2428, 2430]\n  representative_run: 2430\n"
            "  calib_particle: kaon\n  hdphc_iter: 10\n"
        )
        hdprm = self.params / "HDPRM/e72/HodoParam_run02430_K"
        hdphc = self.params / "HDPHC/e72/HodoPHCParam_run02430_K"
        hdprm.parent.mkdir(parents=True)
        hdphc.parent.mkdir(parents=True)
        hdprm.write_bytes(b"approved HDPRM")
        hdphc.write_bytes(b"approved HDPHC")
        lane_state = self.output / "calib/run02430/lanes/hodo/calib_dispatch_state.json"
        lane_state.parent.mkdir(parents=True)
        lane_state.write_text(json.dumps({
            "status": "approved", "finished": True, "rc": 0,
            "approval": {"via": "slack", "at": "2026-12-13T00:00:00Z", "subject_sha": "approved"},
        }))

        def build_subject(run, state):
            group = hodo_group.load_group(group_path)
            params = []
            for key, path in (("HDPRM", hdprm), ("HDPHC", hdphc)):
                params.append({"key": key, "missing": False, "path": str(path.resolve()),
                               "sha": hashlib.sha256(path.read_bytes()).hexdigest()[:16]})
            marker = hashlib.sha256(json.dumps({
                "scope": hodo_group.approval_scope(group),
                "params": [(row["key"], row["sha"]) for row in params],
            }, sort_keys=True).encode()).hexdigest()
            return {"params": params, "hodo_group_scope": hodo_group.approval_scope(group),
                    "families": ["hodo"], "unverified": [], "open_channel_flags": [],
                    "missing": [], "marker": marker}

        self.enterContext(patch.object(hodo_group, "group_for_run",
                                       side_effect=lambda run: hodo_group.load_group(group_path)))
        self.enterContext(patch.object(calib_reference.calib_approval, "is_process_complete",
                                       return_value=True))
        self.enterContext(patch.object(calib_reference.calib_approval, "build_subject",
                                       side_effect=build_subject))
        self.enterContext(patch.object(calib_reference.calib_approval, "subject_missing",
                                       return_value=[]))
        self.enterContext(patch.object(calib_reference.calib_approval, "subject_sha",
                                       side_effect=lambda subject: subject["marker"]))
        self.enterContext(patch.object(calib_reference.calib_approval, "approval_subject_matches",
                                       side_effect=lambda approval, subject:
                                       approval.get("subject_sha") == subject.get("marker")))
        # Pin the current approved parameters as the fixture's approval subject.
        state = json.loads(lane_state.read_text())
        state["approval"]["subject_sha"] = build_subject(2430, state)["marker"]
        lane_state.write_text(json.dumps(state))
        return group_path, hdprm, hdphc

    def test_group_pin_ignores_comments_and_unrelated_default_but_guards_scope_and_params(self):
        group_path, hdprm, hdphc = self.approved_group_fixture()
        with patch.object(calib_reference.calib_approval, "subject_sha",
                          side_effect=lambda subject: subject["marker"]):
            first = calib_reference._hodo_group_source(2428, "kaon")
            original = group_path.read_text()
            group_path.write_text("# harmless comment\n" + original.replace(
                "note: ignored by Hodo scope", "note: changed unrelated default"))
            second = calib_reference._hodo_group_source(2428, "kaon")
            self.assertEqual(first["pin"], second["pin"])
            self.assertNotEqual(first["config_sha"], second["config_sha"])
            with self.assertRaisesRegex(ValueError, "does not match reference particle"):
                calib_reference._hodo_group_source(2428, "pion")

            group_path.write_text(original.replace("runs: [2428, 2430]", "runs: [2428, 2430, 2431]"))
            with self.assertRaisesRegex(ValueError, "approval is not current for its group"):
                calib_reference._hodo_group_source(2428, "kaon")
            group_path.write_text(original)

            hdprm.write_bytes(b"changed HDPRM")
            with self.assertRaisesRegex(ValueError, "approval is not current for its group"):
                calib_reference._hodo_group_source(2428, "kaon")

    def test_prepare_uses_hodo_representative_and_independent_dc_source(self):
        group_path, hdprm, hdphc = self.approved_group_fixture()
        target, source = 2428, 2427
        record = calib_reference.record_path(target)
        record.parent.mkdir(parents=True)
        record.write_text(json.dumps({
            "schema": 1, "run": target, "source_run": source,
            "lanes": list(calib_reference.LANES), "particle": "kaon",
            "momentum": 0.735, "status": "planned",
        }))
        for key, name in (
            ("DCTDC", f"DCTdcParam_run{source:05d}_K"),
            ("DCDRFT", f"DCDriftParam_run{source:05d}_K.root"),
            ("DCGEO", f"DCGeomParam_run{source:05d}_K"),
        ):
            path = self.params / key / "e72" / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(
                "1 BLC1a 0 0 0 0 0 0 0 0 0 0 0\n"
                "2 BLC2a 0 0 0 0 0 0 0 0 0 0 0\n" if key == "DCGEO" else key
            )
        source_matrix = self.params / "TM/e72" / f"D5TransferMatrix_run{source:05d}"
        target_matrix = self.params / "TM/e72" / f"D5TransferMatrix_run{target:05d}"
        source_matrix.parent.mkdir(parents=True)
        source_matrix.write_bytes(b"matrix from DC/D5 source")
        target_user = self.params / "USER/e72" / f"UserParam_run{target:05d}"
        target_user.parent.mkdir(parents=True)
        target_user.write_bytes(b"target windows preserved")

        scope = hodo_group.approval_scope(hodo_group.load_group(group_path))
        group_source = {
            "group": scope, "config_path": str(group_path.resolve()),
            "config_sha": hashlib.sha256(group_path.read_bytes()).hexdigest(),
            "representative_approval_subject_sha": "approved-hodo-subject",
            "parameters": {
                "HDPRM": {"path": str(hdprm.resolve()), "sha": hashlib.sha256(hdprm.read_bytes()).hexdigest()[:16]},
                "HDPHC": {"path": str(hdphc.resolve()), "sha": hashlib.sha256(hdphc.read_bytes()).hexdigest()[:16]},
            },
        }
        group_source["pin"] = hashlib.sha256(json.dumps({
            key: group_source[key] for key in ("group", "representative_approval_subject_sha", "parameters")
        }, sort_keys=True, ensure_ascii=False).encode()).hexdigest()
        pins = {"bcin": "bcin-approved", "bcout": "bcout-approved", "d5": "d5-approved",
                "hodo_group": group_source["pin"]}

        def create_runlist(mode, run, suffix, **kwargs):
            lane = mode.lstrip("-")
            conf = self.analyzer / "param/conf/e72" / f"analyzer_run{run:05d}_{lane}_K.conf"
            conf.parent.mkdir(parents=True, exist_ok=True)
            conf.write_text(
                "USER: param/USER/e72/UserParam_run02428\n"
                "HDPRM: param/HDPRM/example/HodoParam_e72_example\n"
                "HDPHC: param/HDPHC/example/HodoPHCParam_e72_example\n"
                f"DCTDC: param/DCTDC/e72/DCTdcParam_run{source:05d}_K\n"
                f"DCDRFT: param/DCDRFT/e72/DCDriftParam_run{source:05d}_K.root\n"
                f"DCGEO: param/DCGEO/e72/DCGeomParam_run{source:05d}_K\n"
                f"D5MTX: param/TM/e72/D5TransferMatrix_run{target:05d}\n"
            )
            runlist = self.analyzer / "runmanager/runlist/e72" / f"{lane}_run{run:05d}.yml"
            runlist.parent.mkdir(parents=True, exist_ok=True)
            runlist.write_text(yaml.safe_dump({
                "WORKDIR": str(self.analyzer),
                "RUN": {f"run{run:05d}_K_{lane}": {"conf": f"param/conf/e72/{conf.name}"}},
            }))

        with patch.object(calib_reference, "source_subjects", return_value=pins), \
             patch.object(calib_reference, "_hodo_group_source", return_value=group_source), \
             patch.object(calib_reference, "lock_runs", side_effect=lambda runs: nullcontext()), \
             patch.object(calib_reference.calib_runlist, "run_create_runlist", side_effect=create_runlist):
            prepared = calib_reference.prepare(target)
            lanes = calib_reference.snapshot_lanes(target, record.parent)
            group_path.write_text("# comment change\n" + group_path.read_text().replace(
                "note: ignored by Hodo scope", "note: unrelated default changed"))
            lanes_after_yaml_only_edit = calib_reference.snapshot_lanes(target, record.parent)

        self.assertEqual(prepared["source_run"], 2427)
        self.assertEqual(prepared["hodo_group"]["group"]["representative_run"], 2430)
        self.assertTrue(all(row["process_complete"] for row in lanes.values()))
        self.assertNotIn(str(group_path.resolve()), {row["path"] for row in prepared["artifacts"]})
        self.assertTrue(all(row["process_complete"] for row in lanes_after_yaml_only_edit.values()))
        self.assertEqual(target_matrix.read_bytes(), source_matrix.read_bytes())
        for lane in calib_reference.LANES:
            conf = self.analyzer / "param/conf/e72" / f"analyzer_run{target:05d}_{lane}_K.conf"
            params = __import__("common.lib.input_check", fromlist=["read_conf_params"]).read_conf_params(
                conf, keys=("HDPRM", "HDPHC", "DCGEO", "DCTDC", "DCDRFT", "USER", "D5MTX"),
            )
            self.assertEqual(params["HDPRM"].resolve(), hdprm.resolve())
            self.assertEqual(params["HDPHC"].resolve(), hdphc.resolve())
            self.assertEqual(params["DCGEO"].name, f"DCGeomParam_run{source:05d}_K")
            self.assertEqual(params["USER"].resolve(), target_user.resolve())


if __name__ == "__main__":
    unittest.main()
