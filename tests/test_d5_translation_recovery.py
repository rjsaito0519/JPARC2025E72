"""Safety tests for candidate decode retirement; no production paths or jobs."""
from pathlib import Path
from types import SimpleNamespace
import copy
import hashlib
import json
import tempfile
import unittest
from unittest.mock import patch

import yaml
from common.lib import d5_translation_recovery as rec


class CandidateRecoveryTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory(prefix="d5-recovery-test-")
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)
        self.scratch = self.root/"scratch"
        self.analyzer = self.root/"analyzer"
        self.base = self.root/"lane"
        self.base.mkdir()
        self.run = 2686
        self.identity = {"run": self.run, "particle": "K", "parameters": {"DCGEO": "before"}}
        key = json.dumps({"identity": self.identity, "probe_events": 100000}, sort_keys=True).encode()
        self.work = self.scratch/"d5_translation"/"run02686"/hashlib.sha256(key).hexdigest()[:20]
        self.work.mkdir(parents=True)
        self.old = {"run": self.run, "lane": "d5", "generation": "gen", "execution_id": "old"}
        current = dict(self.old, execution_id="current")
        self.owner = {"host": "cw04", "pid": 123, "boot_id": "boot", "start_ticks": "1"}
        self.state = {"run": self.run, "status": "held", "step": "d5_pass", "index": 1,
                      "rc": 3, "finished": False, "plan": {"local": False, "auto": False, "kaon": True},
                      "calib_particle": "kaon", "gate_waiter": True,
                      "gate_waiter_owner": self.owner, "worker_execution": current,
                      "hold": {"id": "hold", "source": "exit_check", "decision": None,
                               "step": "d5_pass", "index": 1, "rc": 3,
                               "lane": "d5", "reason": rec.REASON}}
        self.authority = dict(current, phase="active", owner=self.owner, abandoned_repair_id="repair")
        self.manifest = {"identity": self.identity}
        self.put(self.work/"manifest.json", self.manifest)
        self.trials = []
        for label in ("candidate", "candidate_ref"):
            folder = self.work/label
            folder.mkdir()
            conf, geometry = folder/"analyzer.conf", folder/"geometry"
            conf.write_text("conf")
            geometry.write_text("trial geometry")
            self.trials.append({"key": "run02686_K_translation_"+label,
                                "label": label, "events": None,
                                "reference": label == "candidate_ref",
                                "root": str(folder/("run02686_D5_K_"+label+".root")),
                                "conf": str(conf), "geometry": str(geometry),
                                "conf_sha256": rec._digest(conf),
                                "geometry_sha256": rec._digest(geometry),
                                "bin": str(self.root/"binary"), "data": str(self.root/"raw")})
        self.yml = self.work/"d5trans_run02686_candidate.yml"
        self.doc = {"DEFAULT": {"queue": "s", "qmerge": "s"},
                    "WORKDIR": str(self.analyzer),
                    "RUN": {t["key"]: {**{k: t[k] for k in ("bin", "conf", "data", "root")},
                                      "unit": 25000, "option": "-n 2"} for t in self.trials}}
        self.yml.write_text(yaml.safe_dump(self.doc))
        self.started = {"runlist": str(self.yml), "runlist_sha256": rec._digest(self.yml),
                        "trials": self.trials}
        self.put(self.work/"candidate.started.json", self.started)
        self.attempt_folder = self.scratch/"decode_attempts"/"d5trans_run02686_candidate_exec_old_tag"
        self.attempt_folder.mkdir(parents=True)
        roots = [{"run_key": t["key"], "published": t["root"],
                  "private": str(self.attempt_folder/Path(t["root"]).name)} for t in self.trials]
        self.effective = self.root/"effective.yml"
        effective_doc = copy.deepcopy(self.doc)
        for row in roots:
            effective_doc["RUN"][row["run_key"]]["root"] = row["private"]
        self.effective.write_text(yaml.safe_dump(effective_doc))
        self.attempt = {"worker_execution": self.old, "state": "prepared", "roots": roots,
                        "original_runlist": str(self.yml), "effective_runlist": str(self.effective)}
        self.attempt_path = self.attempt_folder/"_decode_attempt.json"
        self.put(self.attempt_path, self.attempt)
        self.archive = self.base/"abandoned_history"/"repair"
        old_authority = dict(self.old, phase="active")
        old_state = {"status": "stopped", "worker_execution": self.old}
        archived_state = {"status": "running", "worker_execution": self.old}
        for p, v in [(self.archive/"worker_authority.json", old_authority),
                     (self.archive/"calib_dispatch_state.json", archived_state),
                     (self.archive/"executions/old/state.json", archived_state),
                     (self.base/"executions/old/state.json", old_state)]:
            self.put(p, v)
        self.intent = {"phase": "commit_ready", "children_complete": True, "repair_id": "repair",
                       "original_authority": old_authority, "target_authority": {"phase": "stopped"},
                       "target_state": old_state,
                       "pin": {"authority_sha256": rec._digest(self.archive/"worker_authority.json"),
                               "state_sha256": rec._digest(self.archive/"calib_dispatch_state.json"),
                               "snapshot_sha256": rec._digest(self.archive/"executions/old/state.json")}}
        self.put(self.archive/"intent.json", self.intent)
        self.put(self.work/"probes.done.json", {"trials": [{"key": "probe", "root": "probe"}],
                                               "roots": {"probe": ["stable"]}})
        self.put(self.work/"result.json", {"identity": self.identity, "state": "prepared",
                                          "applied": False, "accepted": False,
                                          "budget_s_total_um": 0.})
        self.driver = SimpleNamespace(
            CANDIDATE_D5_PROFILE={"unit": 25000, "option": "-n 2"},
            source_context=lambda run, particle: {"identity": self.identity,
                "binary": self.root/"binary", "raw": self.root/"raw"},
            pending_path=lambda *a: self.root/"pending.json",
            evidence_path=lambda *a: self.root/"receipt.json",
            validate_snapshot=lambda m: None, read=lambda p: json.loads(Path(p).read_text()),
            token=lambda p: ["stable"])
        self.snap = (self.base, None, None, None, self.state, self.authority,
                     {"authority_sha256": "authority"}, {})
        for patcher in (patch.object(rec.config, "SCRATCH_DIR", self.scratch),
                        patch.object(rec.config, "ANALYZER_DIR", self.analyzer),
                        patch.object(rec.calib_lanes, "process_status", return_value="alive"),
                        patch.object(rec, "_batch", return_value={"checked_at": 1})):
            patcher.start()
            self.addCleanup(patcher.stop)

    def put(self, path, obj):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(obj))

    def inspect(self):
        return rec._inspect_locked(self.run, "K", self.driver, self.snap)

    def test_success_only_retires_exact_started_record(self):
        observed = self.inspect()
        before = {p: p.read_bytes() for p in self.root.rglob("*") if p.is_file()}
        result = rec._retire_record(self.work, observed["pin"], observed)
        self.assertTrue(result["retired"])
        self.assertFalse((self.work/"candidate.started.json").exists())
        archive = Path(result["archive"])
        self.assertEqual((archive/"candidate.started.json").read_bytes(),
                         before[self.work/"candidate.started.json"])
        self.assertEqual((archive/"retired.started.json").read_bytes(),
                         before[self.work/"candidate.started.json"])
        for p, raw in before.items():
            if p.name != "candidate.started.json":
                self.assertEqual(p.read_bytes(), raw)

    def test_unsafe_lane_states_fail_closed(self):
        changes = [("status", "running"), ("stop_requested", True), ("hold_requested", True),
                   ("finished", True), ("calib_particle", "Pi"), ("rc", 0),
                   ("gate_waiter", False), ("approval", {"accepted": True})]
        for field, value in changes:
            with self.subTest(field=field):
                original = copy.deepcopy(self.state)
                self.state[field] = value
                with self.assertRaises(ValueError):
                    self.inspect()
                self.state.clear()
                self.state.update(original)

    def test_decided_or_different_hold_rejected(self):
        for key, value in [("decision", "accept"), ("reason", "scientific gate"), ("id", "")]:
            original = copy.deepcopy(self.state["hold"])
            self.state["hold"][key] = value
            with self.assertRaises(ValueError):
                self.inspect()
            self.state["hold"] = original

    def test_unknown_current_owner_rejected(self):
        with patch.object(rec.calib_lanes, "process_status", return_value="unknown"):
            with self.assertRaises(ValueError):
                self.inspect()

    def test_automatic_or_local_plan_rejected(self):
        for plan in ({"local": True}, {"local": False, "auto": True}):
            self.state["plan"] = plan
            with self.assertRaises(ValueError):
                self.inspect()

    def test_changed_geometry_identity_rejected(self):
        self.manifest["identity"] = dict(self.identity, parameters={"DCGEO": "after"})
        self.put(self.work/"manifest.json", self.manifest)
        with self.assertRaises(ValueError):
            self.inspect()

    def test_apply_receipts_never_bypassed(self):
        for name in ("pending.json", "receipt.json"):
            p = self.root/name
            p.write_text("{}")
            with self.assertRaises(ValueError):
                self.inspect()
            p.unlink()

    def test_canonical_root_and_merged_old_root_rejected(self):
        for p in (Path(self.trials[0]["root"]), Path(self.attempt["roots"][0]["private"])):
            p.write_text("output")
            with self.assertRaises(ValueError):
                self.inspect()
            p.unlink()

    def test_broken_canonical_symlink_rejected(self):
        Path(self.trials[0]["root"]).symlink_to(self.root/"absent")
        with self.assertRaises(ValueError):
            self.inspect()

    def test_changed_trial_inputs_rejected(self):
        Path(self.trials[0]["geometry"]).write_text("changed")
        with self.assertRaises(ValueError):
            self.inspect()

    def test_changed_effective_runlist_rejected(self):
        self.effective.write_text("{}")
        with self.assertRaises(ValueError):
            self.inspect()

    def test_unretired_or_changed_old_execution_rejected(self):
        self.put(self.base/"executions/old/state.json", {"status": "running"})
        with self.assertRaises(ValueError):
            self.inspect()

    def test_changed_retirement_archive_rejected(self):
        self.put(self.archive/"worker_authority.json", {"changed": True})
        with self.assertRaises(ValueError):
            self.inspect()

    def test_ambiguous_or_published_attempt_rejected(self):
        self.attempt["state"] = "published"
        self.put(self.attempt_path, self.attempt)
        with self.assertRaises(ValueError):
            self.inspect()

    def test_probe_output_token_changed_rejected(self):
        self.driver.token = lambda p: ["changed"]
        with self.assertRaises(ValueError):
            self.inspect()

    def test_previously_applied_budget_rejected(self):
        result = self.driver.read(self.work/"result.json")
        result["budget_s_total_um"] = 5.
        self.put(self.work/"result.json", result)
        with self.assertRaises(ValueError):
            self.inspect()

    def test_changed_start_pin_keeps_record(self):
        observed = self.inspect()
        started = self.work/"candidate.started.json"
        started.write_text("{}")
        with self.assertRaises(ValueError):
            rec._retire_record(self.work, observed["pin"], observed)
        self.assertTrue(started.exists())

    def test_archive_write_failure_keeps_record(self):
        observed = self.inspect()
        with patch.object(rec.ca, "_archive_bytes", side_effect=OSError("quota")):
            with self.assertRaises(OSError):
                rec._retire_record(self.work, observed["pin"], observed)
        self.assertTrue((self.work/"candidate.started.json").exists())

    def test_receipt_write_failure_keeps_record(self):
        observed = self.inspect()
        with patch.object(rec, "write_json", side_effect=OSError("quota")):
            with self.assertRaises(OSError):
                rec._retire_record(self.work, observed["pin"], observed)
        self.assertTrue((self.work/"candidate.started.json").exists())

    def test_lsf_guards_allow_only_identified_independent_hodo(self):
        # Undo fixture _batch mock to exercise the real parser.
        batch = CandidateRecoveryTests.real_batch
        hodo = ("1 RUN /raw/run02686.dat /decode_attempts/hodo_run02686_exec_owner/"
                "hodo_run02686_exec_owner_run02686_Hodo_hdphc_K_0.root")
        for output, allowed in [(hodo, True), ("", True),
                                ("1 RUN /raw/run02686.dat /d5_candidate.root", False),
                                ("1 RUN /raw/run02686.dat /unknown.root", False),
                                ("malformed", False)]:
            with patch.object(rec.subprocess, "run", return_value=SimpleNamespace(
                    returncode=0, stdout=output)):
                if allowed:
                    batch(self.run)
                else:
                    with self.assertRaises(ValueError):
                        batch(self.run)
        with patch.object(rec.subprocess, "run", return_value=SimpleNamespace(
                returncode=1, stdout="")):
            with self.assertRaises(ValueError):
                batch(self.run)


CandidateRecoveryTests.real_batch = staticmethod(rec._batch)

if __name__ == "__main__":
    unittest.main()
