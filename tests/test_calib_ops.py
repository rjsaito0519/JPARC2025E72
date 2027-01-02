"""Run with python3 -m unittest discover -s tests -v -p 'test_calib_ops.py'."""
import json
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest import mock

REPO = Path(__file__).resolve().parents[1]


class CalibOpsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.out = Path(self.tmp.name) / "out"
        self.out.mkdir()
        if str(REPO) not in sys.path:
            sys.path.insert(0, str(REPO))
        from common.lib import calib_ops, config

        self.ops = calib_ops
        self.cfg_mod = config
        self._old_out = config.OUTPUT_DIR
        config.OUTPUT_DIR = self.out

    def tearDown(self):
        self.cfg_mod.OUTPUT_DIR = self._old_out

    def test_slack_action_requires_the_recorded_current_thread(self):
        state_path = self.ops.ops_state_path(2977).parent / "slack_thread.json"
        state_path.parent.mkdir(parents=True, exist_ok=True)
        thread_ts = f"{time.time():.6f}"
        state_path.write_text(json.dumps({"channel_id": "C1", "thread_ts": thread_ts}))
        self.assertTrue(self.ops.slack_action_thread_is_current(
            2977, "C1", {"thread_ts": thread_ts, "ts": f"{time.time() + 0.1:.6f}"},
        ))
        self.assertFalse(self.ops.slack_action_thread_is_current(
            2977, "C1", {"thread_ts": "99.2", "ts": "99.3"},
        ))
        self.assertFalse(self.ops.slack_action_thread_is_current(
            2977, "C2", {"thread_ts": "100.2"},
        ))
        self.assertFalse(self.ops.slack_action_thread_is_current(2977, "C1", {}))

    def test_parse_calib_text(self):
        op, run, err, extras = self.ops.parse_calib_text("status 3774")
        self.assertEqual((op, run, err, extras), ("status", 3774, "", {}))
        op, run, err, extras = self.ops.parse_calib_text("approve 12")
        self.assertEqual((op, run, err), ("approve", 12, ""))
        self.assertEqual(extras, {})
        op, run, err, extras = self.ops.parse_calib_text(
            "approve 12:abcdefghijklmnop",
        )
        self.assertEqual((op, run, err), ("approve", 12, ""))
        self.assertEqual(extras.get("subject_sha"), "abcdefghijklmnop")
        op, run, err, extras = self.ops.parse_calib_text(
            "approve-warning 3019:warning-subject",
        )
        self.assertEqual((op, run, err), ("approve-warning", 3019, ""))
        self.assertEqual(extras.get("subject_sha"), "warning-subject")
        op, run, err, extras = self.ops.parse_calib_text("revoke 12")
        self.assertEqual((op, run, err), ("revoke", 12, ""))
        op, run, err, extras = self.ops.parse_calib_text("hold 12 human flag")
        self.assertEqual(op, "hold")
        self.assertEqual(run, 12)
        self.assertEqual(err, "")
        self.assertEqual(extras.get("reason"), "human flag")
        op, run, err, extras = self.ops.parse_calib_text("decide 9 continue")
        self.assertEqual((op, run, err), ("decide", 9, ""))
        self.assertEqual(extras.get("action"), "continue")
        op, run, err, extras = self.ops.parse_calib_text("proceed 7")
        self.assertEqual((op, run, err), ("proceed", 7, ""))
        self.assertEqual(extras, {})
        op, run, err, extras = self.ops.parse_calib_text("proceed 7:deadbeef")
        self.assertEqual((op, run, err), ("proceed", 7, ""))
        self.assertEqual(extras.get("hold_id"), "deadbeef")
        op, run, err, extras = self.ops.parse_calib_text("retry 7")
        self.assertEqual((op, run, err), ("retry", 7, ""))
        op, run, err, extras = self.ops.parse_calib_text("retry 7:cafebabe")
        self.assertEqual(extras.get("hold_id"), "cafebabe")
        op, run, err, extras = self.ops.parse_calib_text("gate-stop 7")
        self.assertEqual((op, run, err), ("gate-stop", 7, ""))
        op, run, err, extras = self.ops.parse_calib_text("gate-stop 7:aa11bb22")
        self.assertEqual(extras.get("hold_id"), "aa11bb22")
        op, run, err, extras = self.ops.parse_calib_text("hdphc-again 3")
        self.assertEqual((op, run, err, extras), ("hdphc-again", 3, "", {}))
        op, run, err, extras = self.ops.parse_calib_text("phc-finish 2977:current")
        self.assertEqual((op, run, err), ("phc-finish", 2977, ""))
        self.assertEqual(extras.get("hold_id"), "current")
        op, run, err, extras = self.ops.parse_calib_text("phc-go 2977")
        self.assertEqual((op, run, err, extras), ("phc-go", 2977, "", {}))
        op, run, err, extras = self.ops.parse_calib_text(
            "phc-range 2977 BHT 15 49",
        )
        self.assertEqual((op, run, err), ("phc-range", 2977, ""))
        self.assertEqual(extras.get("det"), "BHT")
        self.assertEqual(extras.get("first"), 15)
        self.assertEqual(extras.get("last"), 49)
        op, run, err, extras = self.ops.parse_calib_text(
            "flag 12 hdprm BH2 seg1 looks bad",
        )
        self.assertEqual(op, "flag")
        self.assertEqual(run, 12)
        self.assertEqual(extras.get("mode"), "hdprm")
        self.assertEqual(extras.get("channel"), "seg1")
        op, run, err, extras = self.ops.parse_calib_text("clear 12 hdprm BH2 seg1")
        self.assertEqual((op, run), ("clear", 12))
        op, run, err, extras = self.ops.parse_calib_text("hold 12")
        self.assertIsNone(op)
        self.assertIn("hold", err)
        op, run, err, extras = self.ops.parse_calib_text("resume")
        self.assertIsNone(op)
        self.assertIn("usage", err)

    def test_run_dispatch_hold_passes_reason(self):
        yml = self.ops.session_yml(11)
        yml.parent.mkdir(parents=True)
        yml.write_text("run: 11\nsteps:\n  - hodo\n", encoding="utf-8")

        def fake_run(cmd, capture_output=True, text=True, timeout=30.0):
            self.assertEqual(cmd[2], "hold")
            self.assertIn("--reason", cmd)
            self.assertEqual(cmd[cmd.index("--reason") + 1], "need look")
            return mock.Mock(returncode=0, stdout="held\n", stderr="")

        with mock.patch.object(self.ops.subprocess, "run", side_effect=fake_run):
            ok, msg = self.ops.run_dispatch(
                "hold", 11, reason="need look", background_resume=False,
            )
        self.assertTrue(ok)
        self.assertIn("held", msg)

    def test_run_dispatch_hdphc_again_background(self):
        yml = self.ops.session_yml(8)
        yml.parent.mkdir(parents=True)
        yml.write_text(
            "run: 8\nkaon: true\nsteps:\n  - hodo\n", encoding="utf-8",
        )

        class FakeProc:
            pid = 5252

        with mock.patch.object(
            self.ops.subprocess, "Popen", return_value=FakeProc(),
        ) as popen:
            ok, msg = self.ops.run_dispatch("hdphc-again", 8)
        self.assertTrue(ok)
        self.assertIn("hdphc-again started", msg)
        self.assertIn("5252", msg)
        args = popen.call_args[0][0]
        self.assertTrue(str(args[1]).endswith("extra_hdphc_iter.py"))
        self.assertIn("--kaon", args)

    def test_user_channel_allowed(self):
        cfg = {
            "allowed_user_ids": ["U1"],
            "allowed_channel_ids": ["C1"],
        }
        self.assertTrue(self.ops.user_channel_allowed(cfg, "U1", "C1"))
        self.assertFalse(self.ops.user_channel_allowed(cfg, "U2", "C1"))
        self.assertFalse(self.ops.user_channel_allowed(cfg, "U1", "C2"))

    def test_run_dispatch_missing_session(self):
        ok, msg = self.ops.run_dispatch("status", 9)
        self.assertFalse(ok)
        self.assertIn("no session", msg)

    def test_run_dispatch_status_subprocess(self):
        yml = self.ops.session_yml(7)
        yml.parent.mkdir(parents=True)
        yml.write_text("run: 7\nsteps:\n  - hodo\n", encoding="utf-8")

        def fake_run(cmd, capture_output=True, text=True, timeout=30.0):
            self.assertEqual(cmd[2], "status")
            self.assertEqual(Path(cmd[3]), yml)
            return mock.Mock(returncode=0, stdout="status ok\n", stderr="")

        with mock.patch.object(self.ops.subprocess, "run", side_effect=fake_run):
            ok, msg = self.ops.run_dispatch("status", 7, background_resume=False)
        self.assertTrue(ok)
        self.assertIn("status ok", msg)


    def test_revoke_forwards_slack_reviewer_and_subject(self):
        yml = self.ops.session_yml(7)
        yml.parent.mkdir(parents=True, exist_ok=True)
        yml.write_text("run: 7\nsteps: []\n", encoding="utf-8")
        with mock.patch.object(self.ops.subprocess, "run", return_value=mock.Mock(
                returncode=0, stdout="revoked", stderr="")) as invoke:
            ok, message = self.ops.run_dispatch("revoke", 7, user_id="U2", subject_sha="prior", reason="review")
        self.assertTrue(ok, message)
        cmd = invoke.call_args.args[0]
        for flag, expected in (("--via", "slack"), ("--user-id", "U2"),
                               ("--subject-sha", "prior"), ("--reason", "review")):
            self.assertEqual(cmd[cmd.index(flag) + 1], expected)

    def test_approval_waits_for_native_exit_without_deadline(self):
        for rc in (0, 7):
            with self.subTest(returncode=rc):
                yml = self.ops.session_yml(7)
                yml.parent.mkdir(parents=True, exist_ok=True)
                yml.write_text("run: 7\nsteps: []\n", encoding="utf-8")
                with mock.patch.object(
                    self.ops.subprocess, "run",
                    return_value=mock.Mock(returncode=rc, stdout="native result", stderr=""),
                ) as invoke:
                    ok, message = self.ops.run_dispatch(
                        "approve", 7, user_id="U1", subject_sha="viewed-subject",
                    )
                self.assertIs(invoke.call_args.kwargs["timeout"], None)
                self.assertEqual(invoke.call_count, 1)
                cmd = invoke.call_args.args[0]
                self.assertEqual(cmd[cmd.index("--via") + 1], "slack")
                self.assertEqual(cmd[cmd.index("--user-id") + 1], "U1")
                self.assertEqual(cmd[cmd.index("--subject-sha") + 1], "viewed-subject")
                self.assertEqual(ok, rc == 0)
                self.assertIn("native result", message)

    def test_warning_approval_records_structured_ack_note_and_subject(self):
        yml = self.ops.session_yml(7)
        yml.parent.mkdir(parents=True, exist_ok=True)
        yml.write_text("run: 7\nsteps: []\n", encoding="utf-8")
        with mock.patch.object(self.ops.subprocess, "run",
                               return_value=mock.Mock(returncode=0, stdout="approved", stderr="")) as invoke:
            ok, _message = self.ops.run_dispatch(
                "approve-warning", 7, user_id="U1", subject_sha="warning-subject")
        self.assertTrue(ok)
        cmd = invoke.call_args.args[0]
        self.assertIn("approve", cmd)
        self.assertEqual(cmd[cmd.index("--via") + 1], "slack")
        self.assertEqual(cmd[cmd.index("--user-id") + 1], "U1")
        self.assertEqual(cmd[cmd.index("--subject-sha") + 1], "warning-subject")
        self.assertEqual(cmd[cmd.index("--note") + 1],
                         "d5_translation_warning_acknowledged")

    def test_nonapproval_dispatch_keeps_deadline(self):
        yml = self.ops.session_yml(7)
        yml.parent.mkdir(parents=True)
        yml.write_text("run: 7\nsteps: []\n", encoding="utf-8")
        for op in ("status", "revoke", "resume"):
            with self.subTest(op=op), mock.patch.object(
                self.ops.subprocess, "run",
                return_value=mock.Mock(returncode=0, stdout="done", stderr=""),
            ) as invoke:
                self.ops.run_dispatch(op, 7, background_resume=False)
                self.assertEqual(invoke.call_args.kwargs["timeout"], 30.0)

    def test_run_dispatch_resume_background(self):
        yml = self.ops.session_yml(8)
        yml.parent.mkdir(parents=True)
        yml.write_text("run: 8\nsteps:\n  - hodo\n", encoding="utf-8")

        class FakeProc:
            pid = 4242

        with mock.patch.object(
            self.ops.subprocess, "Popen", return_value=FakeProc(),
        ) as popen:
            ok, msg = self.ops.run_dispatch("resume", 8)
        self.assertTrue(ok)
        self.assertIn("resume started", msg)
        self.assertIn("4242", msg)
        self.assertTrue(popen.called)

    def test_dedup_window(self):
        self.ops.record_op(3, "stop", "U1")
        dup, msg = self.ops.check_dedup(3, "stop", "U1", window_s=60)
        self.assertTrue(dup)
        self.assertIn("dedup", msg)
        dup2, _ = self.ops.check_dedup(3, "status", "U1", window_s=60)
        self.assertFalse(dup2)

    def test_dedup_is_scoped_to_gate_and_user(self):
        self.ops.record_op(2977, "proceed", "U1", request_key="bcin-gate")
        self.assertTrue(self.ops.check_dedup(2977, "proceed", "U1", request_key="bcin-gate")[0])
        self.assertFalse(self.ops.check_dedup(2977, "proceed", "U1", request_key="bcout-gate")[0])
        self.assertFalse(self.ops.check_dedup(2977, "proceed", "U2", request_key="bcin-gate")[0])

    def _write_held_state(self, run, hold_id, source="step_gate"):
        yml = self.ops.session_yml(run)
        yml.parent.mkdir(parents=True, exist_ok=True)
        yml.write_text("run: %d\nsteps:\n  - hodo\n" % run, encoding="utf-8")
        state = yml.parent / "calib_dispatch_state.json"
        state.write_text(json.dumps({
            "run": run,
            "status": "held",
            "hold": {
                "source": source,
                "step": "hodo_hdprm",
                "index": 0,
                "id": hold_id,
                "decision": None,
            },
        }) + "\n", encoding="utf-8")

    def test_proceed_hold_id_mismatch_rejected(self):
        self._write_held_state(21, "currentid01")
        ok, msg = self.ops.run_dispatch(
            "proceed", 21, hold_id="staleid9999", background_resume=False,
        )
        self.assertFalse(ok)
        self.assertIn("stale step gate", msg)

    def _import_calib_dispatch(self):
        scripts = str(REPO / "calibration" / "scripts")
        if scripts not in sys.path:
            sys.path.insert(0, scripts)
        import calib_dispatch as cd

        return cd

    def test_proceed_hold_id_match_calls_decide(self):
        self._write_held_state(22, "matchid0001")
        cd = self._import_calib_dispatch()
        with mock.patch.object(cd, "apply_decide", return_value={"status": "held"}), \
             mock.patch.object(
                 self.ops.subprocess, "Popen",
                 return_value=mock.Mock(pid=99),
             ) as popen:
            ok, msg = self.ops.run_dispatch(
                "proceed", 22, hold_id="matchid0001", background_resume=True,
            )
        self.assertTrue(ok, msg)
        self.assertIn("decide", msg)
        self.assertTrue(popen.called)

    def test_proceed_with_gate_waiter_skips_resume(self):
        self._write_held_state(23, "waiterid001")
        state_path = self.out / "calib/run00023/calib_dispatch_state.json"
        st = json.loads(state_path.read_text(encoding="utf-8"))
        st["gate_waiter"] = True
        st["gate_waiter_pid"] = 4242
        state_path.write_text(json.dumps(st) + "\n", encoding="utf-8")
        cd = self._import_calib_dispatch()
        with mock.patch.object(cd, "apply_decide", return_value={**st, "status": "stopped"}), \
             mock.patch.object(
                 self.ops.subprocess, "Popen",
                 return_value=mock.Mock(pid=99),
             ) as popen:
            ok, msg = self.ops.run_dispatch(
                "proceed", 23, hold_id="waiterid001", background_resume=True,
            )
        self.assertTrue(ok, msg)
        self.assertIn("decide", msg)
        self.assertFalse(popen.called)
        self.assertIn("no resume", msg)

    def test_proceed_exit_check_waiter_skips_resume(self):
        self._write_held_state(24, "exithold001", source="exit_check")
        state_path = self.out / "calib/run00024/calib_dispatch_state.json"
        st = json.loads(state_path.read_text(encoding="utf-8"))
        st["gate_waiter"] = True
        state_path.write_text(json.dumps(st) + "\n", encoding="utf-8")
        cd = self._import_calib_dispatch()
        with mock.patch.object(cd, "apply_decide", return_value={**st, "status": "stopped"}), \
             mock.patch.object(
                 self.ops.subprocess, "Popen",
                 return_value=mock.Mock(pid=99),
             ) as popen:
            ok, msg = self.ops.run_dispatch(
                "proceed", 24, hold_id="exithold001", background_resume=True,
            )
        self.assertTrue(ok, msg)
        self.assertIn("decide", msg)
        self.assertFalse(popen.called)
        self.assertIn("no resume", msg)


    def _released_waiter_state(self):
        self._write_held_state(25, "released001")
        top = self.out / "calib/run00025/calib_dispatch_state.json"
        state = json.loads(top.read_text())
        top.unlink()
        path = top.parent / "lanes/d5/calib_dispatch_state.json"
        path.parent.mkdir(parents=True)
        owner = {"host": "other-node", "pid": 4242,
                 "start_ticks": "123", "boot_id": "old-boot"}
        ctx = {"run": 25, "lane": "d5", "generation": "generation-a",
               "execution_id": "execution-a"}
        state.update(gate_waiter=True, gate_waiter_owner=owner,
                     worker_execution=ctx)
        state["hold"].update(step="d5_pass", lane="d5")
        path.write_text(json.dumps(state))
        authority = {**ctx, "phase": "stopped", "owner": dict(owner)}
        return state, authority

    def test_released_remote_waiter_resumes_only_its_lane(self):
        from common.lib import calib_lanes, calib_recovery
        state, authority = self._released_waiter_state()
        cd = self._import_calib_dispatch()
        for op in ("proceed", "retry"):
            with self.subTest(op=op), mock.patch.object(
                cd, "apply_decide", return_value={**state, "status": "stopped"},
            ), mock.patch.object(
                calib_lanes, "process_status", return_value="unknown",
            ), mock.patch.object(
                calib_recovery, "authority", return_value=authority,
            ), mock.patch.object(
                self.ops, "_spawn_background", return_value=(True, "started"),
            ) as launch:
                ok, message = self.ops.run_dispatch(op, 25, hold_id="released001")
            self.assertTrue(ok, message)
            self.assertEqual(launch.call_count, 1)
            command = launch.call_args.args[0]
            self.assertEqual(command[1:3], [str(self.ops.DISPATCH_SCRIPT), "resume"])
            self.assertEqual(command[-2:], ["--lane", "d5"])

    def test_uncertain_remote_waiter_does_not_resume_without_matching_release(self):
        from common.lib import calib_lanes, calib_recovery
        state, authority = self._released_waiter_state()
        cd = self._import_calib_dispatch()
        cases = [
            {}, {**authority, "phase": "active"},
            {**authority, "phase": "pending"},
            {**authority, "generation": "different"},
            {**authority, "execution_id": "different"},
            {**authority, "run": 26}, {**authority, "lane": "bcin"},
            {**authority, "owner": {**authority["owner"], "pid": 4243}},
            {**authority, "owner": {**authority["owner"], "boot_id": "different"}},
        ]
        for record in cases:
            with self.subTest(authority=record), mock.patch.object(
                cd, "apply_decide", return_value={**state, "status": "stopped"},
            ), mock.patch.object(
                calib_lanes, "process_status", return_value="unknown",
            ), mock.patch.object(
                calib_recovery, "authority", return_value=record,
            ), mock.patch.object(self.ops, "_spawn_background") as launch:
                ok, message = self.ops.run_dispatch("proceed", 25, hold_id="released001")
            self.assertTrue(ok)
            self.assertIn("no resume", message)
            launch.assert_not_called()

    def test_remote_release_context_must_match_selected_hold_lane(self):
        from common.lib import calib_lanes, calib_recovery
        state, authority = self._released_waiter_state()
        state["worker_execution"]["lane"] = "bcout"
        authority["lane"] = "bcout"
        cd = self._import_calib_dispatch()
        with mock.patch.object(
            cd, "apply_decide", return_value={**state, "status": "stopped"},
        ), mock.patch.object(
            calib_lanes, "process_status", return_value="unknown",
        ), mock.patch.object(
            calib_recovery, "authority", return_value=authority,
        ), mock.patch.object(self.ops, "_spawn_background") as launch:
            ok, message = self.ops.run_dispatch("proceed", 25, hold_id="released001")
        self.assertTrue(ok)
        self.assertIn("no resume", message)
        launch.assert_not_called()

    def test_alive_waiter_keeps_existing_inprocess_continuation(self):
        from common.lib import calib_lanes, calib_recovery
        state, authority = self._released_waiter_state()
        cd = self._import_calib_dispatch()
        with mock.patch.object(
            cd, "apply_decide", return_value={**state, "status": "stopped"},
        ), mock.patch.object(
            calib_lanes, "process_status", return_value="alive",
        ), mock.patch.object(calib_recovery, "authority") as inspect, mock.patch.object(
            self.ops, "_spawn_background",
        ) as launch:
            ok, message = self.ops.run_dispatch("proceed", 25, hold_id="released001")
        self.assertTrue(ok)
        self.assertIn("in-process waiter", message)
        inspect.assert_not_called()
        launch.assert_not_called()

    def test_released_waiter_resume_failure_is_reported(self):
        from common.lib import calib_lanes, calib_recovery
        state, authority = self._released_waiter_state()
        cd = self._import_calib_dispatch()
        with mock.patch.object(
            cd, "apply_decide", return_value={**state, "status": "stopped"},
        ), mock.patch.object(
            calib_lanes, "process_status", return_value="unknown",
        ), mock.patch.object(
            calib_recovery, "authority", return_value=authority,
        ), mock.patch.object(
            self.ops, "_spawn_background", return_value=(False, "lease unavailable"),
        ):
            ok, message = self.ops.run_dispatch("proceed", 25, hold_id="released001")
        self.assertFalse(ok)
        self.assertIn("resume failed", message)
        self.assertIn("lease unavailable", message)

    def test_released_waiter_missing_identity_or_unreadable_proof_fails_closed(self):
        from common.lib import calib_recovery
        state, authority = self._released_waiter_state()
        for field in ("worker_execution", "gate_waiter_owner"):
            with self.subTest(field=field):
                altered = dict(state)
                altered.pop(field)
                self.assertFalse(self.ops._gate_waiter_released(25, altered, expected_lane="d5"))
        with mock.patch.object(calib_recovery, "authority", side_effect=OSError):
            self.assertFalse(self.ops._gate_waiter_released(25, state, expected_lane="d5"))


class SlackBotConfigTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        if str(REPO) not in sys.path:
            sys.path.insert(0, str(REPO))
        from common.lib import local_notify_config as lnc

        self.lnc = lnc
        self.path = Path(self.tmp.name) / "slack_local.yml"

    def test_bot_disabled_and_ok(self):
        self.path.write_text(
            "enabled: true\ntoken: t\nchannel_id: C1\nbot_enabled: false\n",
            encoding="utf-8",
        )
        cfg, st = self.lnc.load_slack_bot_config(self.path)
        self.assertIsNone(cfg)
        self.assertEqual(st, "bot_disabled")

        self.path.write_text(
            "enabled: true\n"
            "token: xoxb-t\n"
            "channel_id: C1\n"
            "bot_enabled: true\n"
            "app_token: xapp-t\n"
            "allowed_user_ids: [U1]\n",
            encoding="utf-8",
        )
        cfg, st = self.lnc.load_slack_bot_config(self.path)
        self.assertEqual(st, "ok")
        self.assertEqual(cfg["allowed_channel_ids"], ["C1"])
        self.assertEqual(cfg["allowed_user_ids"], ["U1"])


class SlackBotHandlerTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.out = Path(self.tmp.name) / "out"
        self.out.mkdir()
        if str(REPO) not in sys.path:
            sys.path.insert(0, str(REPO))
        scripts = str(REPO / "calibration" / "scripts")
        if scripts not in sys.path:
            sys.path.insert(0, scripts)
        from common.lib import config
        import calib_slack_bot as bot

        self.bot = bot
        self.cfg_mod = config
        self._old = config.OUTPUT_DIR
        config.OUTPUT_DIR = self.out
        self.bot_cfg = {
            "token": "x",
            "app_token": "y",
            "channel_id": "C1",
            "allowed_user_ids": ["U1"],
            "allowed_channel_ids": ["C1"],
        }

    def tearDown(self):
        self.cfg_mod.OUTPUT_DIR = self._old

    def test_deny_and_dedup_and_dispatch(self):
        ok, msg, eph = self.bot.handle_calib_request(
            self.bot_cfg, "U2", "C1", "status 1",
        )
        self.assertFalse(ok)
        self.assertTrue(eph)
        self.assertIn("not allowed", msg)

        with mock.patch(
            "common.lib.calib_ops.run_dispatch", return_value=(True, "ok"),
        ):
            ok, msg, eph = self.bot.handle_calib_request(
                self.bot_cfg, "U1", "C1", "status 1",
            )
            self.assertTrue(ok)
            self.assertFalse(eph)
            self.assertIn("status", msg)
            ok2, msg2, eph2 = self.bot.handle_calib_request(
                self.bot_cfg, "U1", "C1", "status 1",
            )
        self.assertTrue(ok2)
        self.assertTrue(eph2)
        self.assertIn("dedup", msg2)


    def _delayed_native_approval(self, returncode, duplicate=False):
        import subprocess
        import time
        from concurrent.futures import ThreadPoolExecutor
        from threading import Event

        ops = self.bot.calib_ops
        yml = ops.session_yml(7)
        yml.parent.mkdir(parents=True)
        yml.write_text("run: 7\nsteps: []\n", encoding="utf-8")
        fixture = self.out / "native_approval.py"
        saved = self.out / "approval_saved"
        release = self.out / "ledger_finished"
        fixture.write_text(
            "import sys, time\nfrom pathlib import Path\n"
            "base = Path(__file__).parent\n"
            "(base / 'approval_saved').write_text('saved')\n"
            "deadline = time.monotonic() + 5\n"
            "while not (base / 'ledger_finished').exists():\n"
            "    if time.monotonic() > deadline: sys.exit(97)\n"
            "    time.sleep(0.005)\n"
            "print('native approval complete')\n"
            f"sys.exit({returncode})\n",
            encoding="utf-8",
        )
        native_run = subprocess.run
        dispatch = ops.run_dispatch
        second_entered = Event()

        def short_dispatch(*args, **kwargs):
            return dispatch(*args, **kwargs, timeout_s=0.02)

        def duplicate_click():
            second_entered.set()
            return self.bot.handle_calib_request(
                self.bot_cfg, "U1", "C1", "approve 7:viewed-subject",
            )

        with mock.patch.object(ops, "DISPATCH_SCRIPT", fixture), mock.patch.object(
            ops, "run_dispatch", side_effect=short_dispatch,
        ), mock.patch.object(
            ops.subprocess, "run", wraps=native_run,
        ) as invoke, mock.patch.object(
            subprocess.Popen, "kill", side_effect=AssertionError("approval was killed"),
        ):
            with ThreadPoolExecutor(max_workers=2) as pool:
                first = pool.submit(
                    self.bot.handle_calib_request,
                    self.bot_cfg, "U1", "C1", "approve 7:viewed-subject",
                )
                try:
                    deadline = time.monotonic() + 2
                    while not saved.exists() and time.monotonic() < deadline:
                        time.sleep(0.005)
                    self.assertTrue(saved.exists())
                    second = pool.submit(duplicate_click) if duplicate else None
                    if second:
                        self.assertTrue(second_entered.wait(timeout=1))
                    # The approval is saved, but its optional ledger sync is still waiting.
                    time.sleep(0.08)
                    self.assertFalse(first.done())
                    if second:
                        self.assertFalse(second.done())
                    self.assertFalse(ops.ops_state_path(7).exists())
                    self.assertEqual(invoke.call_count, 1)
                finally:
                    release.write_text("finished")
                result = first.result(timeout=2)
                repeated = second.result(timeout=2) if second else None
            self.assertEqual(invoke.call_count, 1)
            self.assertIs(invoke.call_args.kwargs["timeout"], None)
        return result, repeated, ops.ops_state_path(7)

    def test_delayed_approval_keeps_lock_then_records_dedup_without_respawn(self):
        result, repeated, receipt = self._delayed_native_approval(0, duplicate=True)
        self.assertTrue(result[0])
        self.assertFalse(result[2])
        self.assertIn("native approval complete", result[1])
        self.assertTrue(repeated[0])
        self.assertTrue(repeated[2])
        self.assertIn("dedup", repeated[1])
        self.assertTrue(receipt.exists())

    def test_delayed_approval_failure_is_not_recorded_as_success(self):
        result, _, receipt = self._delayed_native_approval(7)
        self.assertFalse(result[0])
        self.assertFalse(result[2])
        self.assertFalse(receipt.exists())



if __name__ == "__main__":
    unittest.main()
