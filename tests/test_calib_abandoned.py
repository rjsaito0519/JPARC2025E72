"""Isolated fail-closed tests; no real worker, scheduler or parameter operations."""
import copy
import fcntl
import hashlib
import json
from pathlib import Path
import socket
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from common.lib import calib_abandoned as ca


class AbandonedWorkerTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.output = self.root/"output"
        self.patch(ca.config, "OUTPUT_DIR", new=self.output)
        self.run, self.lane = 12, "bcin"
        self.base = self.output/"calib/run00012/lanes/bcin"
        self.base.mkdir(parents=True)
        self.ctx = {"run": 12, "lane": "bcin", "generation": "gen", "execution_id": "exec"}
        self.owner = {"host": socket.gethostname().split(".")[0], "pid": 2000000001,
                      "start_ticks": "123", "boot_id":
                      Path("/proc/sys/kernel/random/boot_id").read_text().strip()}
        self.state = {"run": 12, "status": "running", "finished": False,
                      "step": "dc_t0", "index": 0, "rc": None, "worker": self.owner,
                      "worker_execution": self.ctx, "steps": [],
                      "plan": {"local": False, "auto": False}, "stop_requested": False,
                      "hold_requested": False}
        self.authority = dict(self.ctx, owner=self.owner, phase="active",
                              allowed_host=self.owner["host"])
        self.sp = self.base/"calib_dispatch_state.json"
        self.ap = self.base/"worker_authority.json"
        self.ep = self.base/"executions/exec/state.json"
        self.ep.parent.mkdir(parents=True)
        (self.base/"execution_gen.lock").touch()
        self.write_all()
        self.parent = self.output/"calib/run00012/calib_dispatch_state.json"
        self.write(self.parent, {"status": "running", "lanes": {"d5": "pending"}})
        self.parent_raw = self.parent.read_bytes()
        self.process = self.patch(ca.calib_lanes, "process_status", return_value="dead")
        self.scheduler = self.patch(ca.subprocess, "run", return_value=
                                    SimpleNamespace(returncode=0, stdout="", stderr=""))
        # Match the production write_state/stamp_state synchronization contract.
        def write_state(run, value, *, lane):
            result = ca.calib_recovery.stamp_state(self.sp, value)
            ca.write_json(self.sp, result)
        self.patch(ca, "_cd", return_value=SimpleNamespace(write_state=write_state))

    def patch(self, target, name, **kwargs):
        p = patch.object(target, name, **kwargs)
        result = p.start()
        self.addCleanup(p.stop)
        return result

    def write(self, path, value):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(value, indent=2)+"\n")

    def write_all(self):
        self.write(self.sp, self.state)
        self.write(self.ep, self.state)
        self.write(self.ap, self.authority)

    def inspect(self, **kwargs):
        options = {"child_identities": [], "children_complete": True}
        options.update(kwargs)
        return ca.inspect(self.run, self.lane, **options)

    def repair(self, pin=None, **kwargs):
        if pin is None:
            pin = self.inspect()["pin"]
        options = {"expected_pin": pin, "child_identities": [],
                   "children_complete": True, "reason": "Verified abandoned lifetime"}
        options.update(kwargs)
        return ca.repair(self.run, self.lane, **options)

    def test_real_native_dispatch_import_from_repository_python_c(self):
        # Fresh interpreter: do not let mocks or tests' import paths hide the
        # script-sibling calib_session dependency used by production dispatch.
        command = [sys.executable, "-B", "-c",
                   "from common.lib.calib_abandoned import _cd; assert callable(_cd().write_state)"]
        with subprocess.Popen(command, cwd=Path(ca.__file__).resolve().parents[2],
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) as process:
            stdout, stderr = process.communicate(timeout=30)
        self.assertEqual(0, process.returncode, stderr)

    def test_native_import_failure_precedes_every_live_mutation(self):
        originals = {p: p.read_bytes() for p in (self.sp, self.ap, self.ep)}
        pin = self.inspect()["pin"]
        with patch.object(ca, "_cd", side_effect=ImportError("missing sibling")):
            with self.assertRaises(ImportError):
                self.repair(pin)
        self.assertFalse((self.base/"abandoned_history").exists())
        self.assertEqual(originals, {p: p.read_bytes() for p in originals})

    def test_inspect_pins_three_exact_inputs_and_queries_scheduler_once(self):
        originals = [p.read_bytes() for p in (self.sp, self.ap, self.ep)]
        proof = self.inspect()
        self.assertEqual(3, len(proof["pin"]))
        self.assertEqual(originals, [p.read_bytes() for p in (self.sp, self.ap, self.ep)])
        self.assertFalse((self.base/"abandoned_history").exists())
        self.scheduler.assert_called_once()
        self.assertEqual(["bjobs", "-u", "sryuta", "-noheader", "-o",
                          "jobid stat job_name:256"], self.scheduler.call_args.args[0])

    def test_alive_unknown_and_remote_owners_refused(self):
        for status in ("alive", "unknown"):
            self.process.return_value = status
            with self.subTest(status=status), self.assertRaisesRegex(ValueError, "alive or unknown"):
                self.inspect()
        self.process.return_value = "dead"
        self.owner["host"] = "different-host"
        self.write_all()
        with self.assertRaisesRegex(ValueError, "same-host"):
            self.inspect()

    def test_same_boot_requires_complete_capture_and_every_child_dead(self):
        with self.assertRaisesRegex(ValueError, "complete saved child capture"):
            self.inspect(children_complete=False)
        child = dict(self.owner, pid=2000000002)
        self.process.side_effect = lambda o: "alive" if o["pid"] == child["pid"] else "dead"
        with self.assertRaisesRegex(ValueError, "alive or unknown"):
            self.inspect(child_identities=[child])

    def test_host_reboot_proves_old_children_without_historical_capture(self):
        self.owner["boot_id"] = "previous-boot"
        self.write_all()
        proof = self.inspect(children_complete=False)
        self.assertEqual("running", proof["status"])
        result = self.repair(proof["pin"], children_complete=False)
        self.assertTrue(result["committed"])

    def test_busy_generation_lease_refused(self):
        with (self.base/"execution_gen.lock").open("r") as lease:
            fcntl.flock(lease.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            with self.assertRaisesRegex(ValueError, "busy"):
                self.inspect()

    def test_pin_change_and_snapshot_mismatch_refused(self):
        pin = self.inspect()["pin"]
        self.state["updated_at"] = "new"
        self.write_all()
        with self.assertRaisesRegex(ValueError, "Pinned"):
            self.repair(pin)
        self.write(self.ep, dict(self.state, status="held"))
        with self.assertRaisesRegex(ValueError, "snapshots disagree"):
            self.inspect()

    def test_active_unknown_or_failed_scheduler_refused(self):
        for text in ("123 RUN decode_run00012\n", "124 UNKWN merge_run12\n",
                     "125 PEND run0012_more\n", "malformed\n"):
            self.scheduler.return_value = SimpleNamespace(returncode=0, stdout=text, stderr="")
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.inspect()
        self.scheduler.return_value = SimpleNamespace(returncode=1, stdout="", stderr="unavailable")
        with self.assertRaisesRegex(ValueError, "LSF query failed"):
            self.inspect()
        self.scheduler.side_effect = subprocess.TimeoutExpired("bjobs", 20)
        with self.assertRaises(subprocess.TimeoutExpired):
            self.inspect()

    def test_explicit_other_dc_native_names_are_independent(self):
        names = [
            "bcout_run00012_exec_abc123_suffix/run00012_BcOut_drift_K_0.root",
            "*/raw/run00012.dat /scratch/bcout_run00012_exec_abc_suffix/bcout_run00012_exec_abc_suffix_run00012_BcOut_drift_K_4.root",
            "run00012_BcOut_drift_K_0.root",
            "BcOut_run00012_part0",
        ]
        for name in names:
            with self.subTest(name=name):
                self.scheduler.return_value = SimpleNamespace(returncode=0,
                    stdout="123 PEND "+name+"\n", stderr="")
                self.inspect()
        self.assertTrue(ca._independent_dc_sibling("bcin_run00012_exec_abc/run00012_BcIn_tdc.root", 12, "bcout"))

    def test_ambiguous_own_d5_or_mixed_same_run_jobs_remain_blocked(self):
        names = ["run00012_decode", "run00012_BcIn_drift_K_0.root",
                 "d5_run00012_exec_abc", "run00012_D5_K.root",
                 "bcout_run00012_exec_abc/run00012_BcIn.root",
                 "bcin_run00012_exec_abc/run00012_BcOut.root",
                 "bcout_run00012_exec_abc/run00012_D5.root",
                 "bcout_run00013_exec_abc/run00012.dat",
                 "overbcout_run00012_exec_abc", "run00012_BcOutTracking.root"]
        for name in names:
            with self.subTest(name=name):
                self.scheduler.return_value = SimpleNamespace(returncode=0,
                    stdout="123 PEND "+name+"\n", stderr="")
                with self.assertRaisesRegex(ValueError, "active or unknown"):
                    self.inspect()
        self.assertFalse(ca._independent_dc_sibling("run00012_BcOut_drift_K.root", 12, "d5"))
        with patch.object(ca.subprocess, "run", return_value=SimpleNamespace(returncode=0,
                stdout="123 RUN run00012_BcOut_drift_K.root\n", stderr="")):
            with self.assertRaisesRegex(ValueError, "active or unknown"):
                ca._batch(12, "d5")

    def test_unrelated_run_and_terminal_jobs_are_not_active(self):
        self.scheduler.return_value = SimpleNamespace(returncode=0,
            stdout="1 RUN run00013\n2 DONE run12\n3 EXIT merge_run00012\n", stderr="")
        self.inspect()

    def test_explicit_stops_holds_approvals_and_local_refused(self):
        for extra in ({"stop_requested": True}, {"hold_requested": True},
                      {"approval": {"status": "approved"}}, {"finished": True},
                      {"status": "stopped"}, {"plan": {"local": True}},
                      {"plan": {"local": False, "auto": True}}):
            with self.subTest(extra=extra):
                original = copy.deepcopy(self.state)
                self.state.update(extra)
                self.write_all()
                with self.assertRaises(ValueError):
                    self.inspect()
                self.state = original
        self.write_all()

    def test_held_gate_preserves_hold_qa_id_and_status(self):
        self.state.update(status="held", rc=0, gate_waiter=True,
                          gate_waiter_pid=self.owner["pid"], gate_waiter_owner=self.owner,
                          hold={"source": "step_gate", "id": "gate", "step": "dc_t0",
                                "index": 0, "reason": "QA review", "qa": {"pdf": "qa.pdf"}},
                          qa={"subject_sha": "scientific-subject"})
        self.state.pop("worker")
        self.write_all()
        original_hold = copy.deepcopy(self.state["hold"])
        result = self.repair()
        after = json.loads(self.sp.read_text())
        self.assertTrue(result["committed"])
        self.assertEqual("held", after["status"])
        self.assertEqual(original_hold, after["hold"])
        self.assertEqual(self.state["qa"], after["qa"])
        self.assertNotIn("gate_waiter", after)
        self.assertEqual(after, json.loads(self.ep.read_text()))
        self.assertEqual(self.parent_raw, self.parent.read_bytes())

    def test_native_gate_bookkeeping_drift_preserves_canonical_gate(self):
        self.state.update(status="held", rc=0, hold={"source": "step_gate", "id": "gate",
                          "step": "dc_t0", "index": 0, "qa": {"subject": "same"}})
        self.state.pop("worker")
        self.write_all()
        canonical = dict(self.state, gate_waiter=True, gate_waiter_pid=self.owner["pid"],
                         gate_waiter_owner=self.owner, updated_at="gate-registered")
        self.write(self.sp, canonical)
        proof = self.inspect()
        self.assertNotEqual(proof["pin"]["state_sha256"], proof["pin"]["snapshot_sha256"])
        result = self.repair(proof["pin"])
        self.assertTrue(result["committed"])
        after = json.loads(self.sp.read_text())
        self.assertEqual(canonical["hold"], after["hold"])
        self.assertNotIn("gate_waiter", after)
        self.assertEqual(after, json.loads(self.ep.read_text()))

    def test_scientific_gate_drift_is_refused(self):
        self.state.update(status="held", rc=0, hold={"source": "step_gate", "id": "gate",
                          "step": "dc_t0", "index": 0})
        self.state.pop("worker")
        self.write_all()
        for extra in ({"index": 1}, {"step": "dc_drift"}, {"hold": dict(self.state["hold"], decision="continue")},
                      {"qa": {"subject": "changed"}}):
            self.write(self.sp, dict(self.state, **extra))
            with self.subTest(extra=extra), self.assertRaisesRegex(ValueError, "snapshots disagree"):
                self.inspect()
        self.write(self.sp, self.state)

    def test_scheduler_numbers_in_hash_or_jobid_are_not_run_names(self):
        self.scheduler.return_value = SimpleNamespace(returncode=0,
            stdout="12300012 RUN hash_00012_more\n12 RUN unrelated_job\n3 RUN overrun00012\n", stderr="")
        self.inspect()

    def test_decided_gate_refused(self):
        self.state.update(status="held", hold={"source": "step_gate", "id": "gate",
                          "step": "dc_t0", "index": 0, "decision": "continue"})
        self.write_all()
        with self.assertRaisesRegex(ValueError, "undecided"):
            self.inspect()

    def test_running_becomes_retry_same_step_and_archives_exact_inputs(self):
        originals = {p: p.read_bytes() for p in (self.sp, self.ap, self.ep)}
        result = self.repair()
        after = json.loads(self.sp.read_text())
        self.assertEqual(("stopped", 1, "dc_t0", 0),
                         (after["status"], after["rc"], after["step"], after["index"]))
        self.assertEqual("stopped", json.loads(self.ap.read_text())["phase"])
        self.assertEqual(after, json.loads(self.ep.read_text()))
        self.assertEqual(self.parent_raw, self.parent.read_bytes())
        for path, raw in originals.items():
            self.assertEqual(raw, (Path(result["archive"])/path.relative_to(self.base)).read_bytes())

    def test_archive_io_failure_changes_no_live_state(self):
        originals = {p: p.read_bytes() for p in (self.sp, self.ap, self.ep)}
        pin = self.inspect()["pin"]
        with patch.object(ca, "_archive_bytes", side_effect=OSError("quota")):
            with self.assertRaises(OSError):
                self.repair(pin)
        self.assertEqual(originals, {p: p.read_bytes() for p in originals})

    def test_partial_snapshot_write_is_fenced_and_recoverable(self):
        pin = self.inspect()["pin"]
        cd = ca._cd()
        def snapshot_only(run, value, *, lane):
            ca.write_json(self.ep, value)
            raise OSError("quota before mirror")
        with patch.object(cd, "write_state", side_effect=snapshot_only):
            with self.assertRaisesRegex(RuntimeError, "resume is fenced"):
                self.repair(pin)
        authority = json.loads(self.ap.read_text())
        self.assertEqual(ca.BLOCKED_HOST, authority["allowed_host"])
        intent_path = Path(authority["abandoned_intent"])
        result = ca.finish_repair(self.run, self.lane, intent_path=intent_path,
            expected_intent_sha=hashlib.sha256(intent_path.read_bytes()).hexdigest(),
            child_identities=[], children_complete=True)
        self.assertTrue(result["committed"])
        self.assertEqual(json.loads(self.sp.read_text()), json.loads(self.ep.read_text()))

    def test_final_authority_io_failure_leaves_fence_and_recoverable_ready_intent(self):
        pin = self.inspect()["pin"]
        real_write = ca.write_json
        def fail_commit(path, value):
            if path == self.ap and value.get("phase") == "stopped":
                raise OSError("quota at commit")
            return real_write(path, value)
        with patch.object(ca, "write_json", side_effect=fail_commit):
            with self.assertRaisesRegex(RuntimeError, "resume is fenced"):
                self.repair(pin)
        authority = json.loads(self.ap.read_text())
        self.assertEqual("pending", authority["phase"])
        intent_path = Path(authority["abandoned_intent"])
        self.assertEqual("commit_ready", json.loads(intent_path.read_text())["phase"])
        result = ca.finish_repair(self.run, self.lane, intent_path=intent_path,
            expected_intent_sha=hashlib.sha256(intent_path.read_bytes()).hexdigest(),
            child_identities=[], children_complete=True)
        self.assertTrue(result["committed"])

    def test_partial_publication_fences_resume_and_can_finish_pinned_intent(self):
        pin = self.inspect()["pin"]
        cd = ca._cd()
        with patch.object(cd, "write_state", side_effect=OSError("quota")):
            with self.assertRaisesRegex(RuntimeError, "resume is fenced"):
                self.repair(pin)
        authority = json.loads(self.ap.read_text())
        self.assertEqual(("pending", ca.BLOCKED_HOST),
                         (authority["phase"], authority["allowed_host"]))
        with self.assertRaisesRegex(ValueError, "pending or unresolved"):
            self.inspect()
        intent_path = Path(authority["abandoned_intent"])
        raw = intent_path.read_bytes()
        with self.assertRaisesRegex(ValueError, "Pinned repair intent"):
            ca.finish_repair(self.run, self.lane, intent_path=intent_path,
                            expected_intent_sha="0"*64, child_identities=[],
                            children_complete=True)
        result = ca.finish_repair(self.run, self.lane, intent_path=intent_path,
                                 expected_intent_sha=hashlib.sha256(raw).hexdigest(),
                                 child_identities=[], children_complete=True)
        self.assertTrue(result["committed"])
        self.assertEqual("stopped", json.loads(self.ap.read_text())["phase"])
        self.assertEqual(json.loads(self.sp.read_text()), json.loads(self.ep.read_text()))


if __name__ == "__main__":
    unittest.main()
