#!/usr/bin/env python3
"""Calibration state ops (separate from ./calib.py launcher).

Works from another terminal / cw node that shares the same paths.py:
  state lives under OUTPUT_DIR/calib/runXXXXX/.

Usage:
  ./ops.py status  <run>
  ./ops.py stop    <run> [--lane LANE]
  ./ops.py resume  <run> [--lane LANE] [--local] [--dry]
  ./ops.py reconcile <run> --dead-pid PID --subject-sha SHA --process-proof PATH --reason TEXT [--dry]
  ./ops.py rewind  <run> --lane LANE --step STEP
  ./ops.py refresh-qa <run> --lane bcin|bcout [--local] [--dry]
  ./ops.py hold    <run> [reason…]
  ./ops.py decide  <run> refit|continue|resi-again [--note TEXT]
  ./ops.py approve <run> [--note TEXT]
  ./ops.py revoke  <run> [--reason TEXT]

Primary judgment path is Slack /calib …. stop/hold are cooperative
(honored at the next step boundary, not an immediate kill).
"""
import os
import sys
from pathlib import Path

# Parallelize decode jobs, not idle vendor thread pools in every driver.
os.environ.setdefault("OMP_NUM_THREADS", "1")

sys.path.append(str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import calib_dispatch as cd  # noqa: E402
import calib_session as cs  # noqa: E402
from common.lib import runner, slack_notify  # noqa: E402


#_____________________________________________________________________________
def resolve_cfg(run, *, local=None):
    path = cs.session_path(run)
    if not path.is_file():
        runner.fail(
            f"session not found: {path} "
            f"(start with ./calib.py {run} first)"
        )
    if local is True:
        cs.set_session_local(path, True)
    elif local is False:
        cs.set_session_local(path, False)
    _, cfg = cd.load_config(path)
    for i, raw in enumerate(cfg["steps"]):
        cd.normalize_step(raw, i)
    return path, cfg


#_____________________________________________________________________________
def parse_args():
    p = runner.Parser(__doc__)
    p.add_argument(
        "command",
        choices=(
            "status", "stop", "resume", "rewind", "recover", "refresh-qa", "hold",
            "decide", "approve", "revoke", "reconcile", "refresh-parent", "repair-worker", "repair-hodo", "repair-d5-decode",
        ),
    )
    p.add_argument("run", type=int, help="run number")
    p.add_argument(
        "rest", nargs="*",
        help="hold: reason words; decide: refit|continue",
    )
    p.add_argument("--lane", choices=("hodo", "bcin", "bcout", "d5"),
                   help="resume/rewind: operate on one lane only")
    p.add_argument("--step", help="rewind: target step name in the lane plan")
    p.add_argument("--index", type=int,
                   help="rewind: occurrence index when the step is repeated")
    p.add_argument("--reopen-completed", action="store_true",
                   help="rewind: reopen completed QA, archive it and revoke its approval")
    p.add_argument("--subject-sha",
                   help="rewind: pin final QA; reconcile: exact raw parent-state SHA256")
    p.add_argument("--qa-only", action="store_true",
                   help="rewind: repeat final DC QA without updating parameters")
    p.add_argument("--dead-pid", type=int,
                   help="rewind/reconcile: PID verified exited after a targeted stop")
    p.add_argument("--process-proof", type=Path,
                   help="reconcile: captured PID/PPID JSON list; passing attests complete local "
                        "process-group coverage on this host/boot, with no unlisted/remote jobs")
    p.add_argument("--local", action="store_true",
                   help="resume: myrun --local")
    p.add_argument("--dry", "--dry-run", dest="dry_run", action="store_true",
                   help="resume: print iterate commands only")
    p.add_argument("--assume-host-down", action="store_true",
                   help="recover only: explicit operator assumption; not a process-death claim")
    p.add_argument("--from-host", help="recover: previous worker host")
    p.add_argument("--owner-sha", help="recover: SHA256 of the inspected worker owner")
    p.add_argument("--retire-job-dir", action="append", type=Path, default=[],
                   help="recover: explicit obsolete runmanager_local attempt directory")
    p.add_argument("--resume-after-recovery", action="store_true",
                   help="recover: rewind the interrupted stage and resume with manual gates")
    p.add_argument("--repair-pin", type=Path,
                   help="repair-worker: private JSON receipt from the dry inspection")
    p.add_argument("--note", default=None, help="decide/approve note")
    p.add_argument("--reason", default=None, help="hold/revoke reason")
    return p.parse_args()


#_____________________________________________________________________________
def main():
    a = parse_args()
    if a.run < 1:
        runner.fail("run must be >= 1")

    if a.command == "repair-d5-decode":
        import json
        from common.lib import d5_translation_recovery
        if a.lane != "d5" or not a.reason:
            runner.fail("repair-d5-decode requires --lane d5 and --reason")
        _, saved_cfg = resolve_cfg(a.run)
        particle = "K" if saved_cfg.get("kaon") else "Pi"
        try:
            if a.dry_run:
                result = d5_translation_recovery.inspect(a.run, particle)
            else:
                if a.repair_pin is None:
                    runner.fail("repair-d5-decode requires --repair-pin from dry inspection")
                receipt = json.loads(a.repair_pin.read_text())
                if receipt.get("run") != a.run or receipt.get("particle") != particle:
                    raise ValueError("Inspection receipt targets another run/particle")
                result = d5_translation_recovery.retire(
                    a.run, particle, expected_pin=receipt["pin"], reason=a.reason,
                )
        except (OSError, ValueError, RuntimeError) as error:
            runner.fail(str(error))
        print(json.dumps(result, sort_keys=True))
        return

    if a.command == "repair-hodo":
        import json
        from common.lib import calib_abandoned_hodo
        if a.lane != "hodo" or not a.reason:
            runner.fail("repair-hodo requires --lane hodo and --reason")
        try:
            if a.dry_run:
                result = calib_abandoned_hodo.inspect(a.run)
            else:
                if a.repair_pin is None:
                    runner.fail("repair-hodo requires --repair-pin from a dry inspection")
                receipt = json.loads(a.repair_pin.read_text())
                if receipt.get("run") != a.run:
                    raise ValueError("Inspection receipt targets another run")
                result = calib_abandoned_hodo.repair(
                    a.run, expected_pin=receipt["pin"], reason=a.reason,
                )
        except (OSError, ValueError, RuntimeError) as error:
            runner.fail(str(error))
        print(json.dumps(result, sort_keys=True))
        return

    if a.command == "repair-worker":
        import json
        from common.lib import calib_abandoned
        if not a.lane or not a.reason:
            runner.fail("repair-worker requires --lane and --reason; preserves all undecided QA")
        try:
            if a.dry_run:
                result = calib_abandoned.inspect(a.run, a.lane)
            else:
                if a.repair_pin is None:
                    runner.fail("repair-worker requires --repair-pin from a dry inspection")
                receipt = json.loads(a.repair_pin.read_text())
                if receipt.get("run") != a.run or receipt.get("lane") != a.lane:
                    raise ValueError("Inspection receipt targets another lane")
                result = calib_abandoned.repair(
                    a.run, a.lane, expected_pin=receipt["pin"],
                    child_identities=receipt["child_identities"],
                    children_complete=receipt["children_complete"], reason=a.reason,
                )
        except (OSError, ValueError, RuntimeError) as error:
            runner.fail(str(error))
        print(json.dumps(result, sort_keys=True))
        return

    if a.command == "refresh-parent":
        from common.lib import calib_coordinator_reconcile
        try:
            result = calib_coordinator_reconcile.refresh_live_parent(
                a.run, dry_run=a.dry_run,
            )
        except (OSError, ValueError, RuntimeError) as error:
            runner.fail(str(error))
        runner.info(f"coordinator parent refresh: {result}")
        return

    if a.command == "reconcile":
        from common.lib.calib_coordinator_reconcile import reconcile
        if a.lane or a.dead_pid is None or not a.subject_sha or not a.reason or not a.process_proof:
            runner.fail("reconcile requires --dead-pid, --subject-sha, --process-proof and --reason; no --lane")
        try:
            proof = reconcile(a.run, dead_pid=a.dead_pid, expected_parent_sha=a.subject_sha,
                              reason=a.reason, process_proof=a.process_proof, dry_run=a.dry_run)
        except (OSError, ValueError, RuntimeError) as error:
            runner.fail(str(error))
        runner.info(f"coordinator reconciliation: {proof}")
        return

    if a.command == "status":
        _, cfg = resolve_cfg(a.run)
        if a.lane:
            from common.lib import calib_recovery
            runner.info(f"worker inspection: {calib_recovery.inspect_worker(a.run, a.lane)}")
        cd.do_status(cfg)

    if a.command == "stop":
        _, cfg = resolve_cfg(a.run)
        cd.do_stop(cfg, lane=a.lane)

    if a.command == "resume":
        _, cfg = resolve_cfg(a.run, local=True if a.local else None)
        cd.do_resume(cfg, a.dry_run, lane=a.lane)

    if a.command == "recover":
        from common.lib import calib_recovery
        if not a.lane or not a.from_host or not a.owner_sha:
            runner.fail("recover requires --lane, --from-host and --owner-sha from the inspected heartbeat")
        _, cfg = resolve_cfg(a.run, local=True if a.local else None)
        state = cd.read_state(a.run, lane=a.lane) or {}
        try:
            recovery = calib_recovery.recover_lane(
                cfg, a.lane, from_host=a.from_host, assume_host_down=a.assume_host_down,
                expected_owner_sha=a.owner_sha, reason=a.reason,
                job_dirs=a.retire_job_dir, dry_run=a.dry_run,
            )
        except (ValueError, RuntimeError, TimeoutError) as error:
            runner.fail(str(error))
        runner.info(f"recovery: {recovery}")
        if a.dry_run or not a.resume_after_recovery:
            return
        try:
            cd.do_rewind(cfg, a.lane, state["step"], target_index=state["index"])
        except SystemExit as error:
            if error.code != runner.EXIT_OK:
                raise
        cd.do_resume(cfg, False, lane=a.lane)
        return

    if a.command == "rewind":
        if not a.lane or not a.step:
            runner.fail("rewind requires --lane and --step")
        _, cfg = resolve_cfg(a.run)
        try:
            cd.do_rewind(
                cfg, a.lane, a.step, target_index=a.index,
                confirmed_dead_pid=a.dead_pid,
                reopen_completed=a.reopen_completed,
                expected_subject_sha=a.subject_sha,
                qa_only=a.qa_only,
            )
        except SystemExit as error:
            if error.code != runner.EXIT_OK:
                raise
        rewound = cd.read_state(a.run, lane=a.lane) or {}
        if (not a.qa_only and rewound.get("index") == 0
                and rewound.get("step") == a.step):
            thread_ok, thread_message = slack_notify.begin_lane_attempt(a.run, a.lane)
            if not thread_ok:
                runner.warn(f"run{a.run:05d}: Slack thread boundary not saved: {thread_message}")
            else:
                runner.info(f"run{a.run:05d}: Slack thread boundary: {thread_message}")
        sys.exit(runner.EXIT_OK)

    if a.command == "refresh-qa":
        if a.lane not in ("bcin", "bcout"):
            runner.fail("refresh-qa requires --lane bcin|bcout")
        _, cfg = resolve_cfg(a.run, local=True if a.local and not a.dry_run else None)
        if cfg.get("auto"):
            runner.fail("refresh-qa requires auto:false so the new QA waits for manual approval")
        state = cd.read_state(a.run, lane=a.lane)
        if not state or not cd.calib_approval.is_process_complete(state):
            runner.fail("refresh-qa requires a completed lane; resume the existing unfinished work instead")
        steps = (state.get("plan") or {}).get("steps") or []
        if not steps or steps[-1].get("name") != "dc_reso":
            runner.fail("refresh-qa requires final dc_reso in the saved plan")
        current = cd.calib_approval.subject_sha(cd.calib_approval.build_subject(a.run, state))
        if a.subject_sha and a.subject_sha != current:
            runner.fail("final QA subject changed; inspect the current lane")
        if a.dry_run:
            print(f"[dry-run] reopen [{a.lane}] final dc_reso as QA-only; parameters retained; manual final approval")
            return
        try:
            cd.do_rewind(
                cfg, a.lane, "dc_reso", target_index=len(steps)-1,
                reopen_completed=True, expected_subject_sha=current, qa_only=True,
            )
        except SystemExit as error:
            if error.code != runner.EXIT_OK:
                raise
        cd.do_resume(cfg, False, lane=a.lane)
        return

    if a.command == "hold":
        reason = a.reason
        if a.rest:
            reason = " ".join(a.rest) if reason is None else reason
        _, cfg = resolve_cfg(a.run)
        cd.do_hold(cfg, reason)

    if a.command == "decide":
        if not a.rest:
            runner.fail("decide requires refit|continue|resi-again")
        action = a.rest[0]
        if action not in cd.DECIDE_ACTIONS:
            runner.fail(f"decide action must be refit|continue|resi-again, got {action!r}")
        if len(a.rest) > 1 and a.note is None:
            a.note = " ".join(a.rest[1:])
        _, cfg = resolve_cfg(a.run)
        cd.do_decide(cfg, action, a.note)

    if a.command == "approve":
        _, cfg = resolve_cfg(a.run)
        cd.do_approve(cfg, a.note, "cli", None, None)

    if a.command == "revoke":
        reason = a.reason
        if a.rest and reason is None:
            reason = " ".join(a.rest)
        _, cfg = resolve_cfg(a.run)
        cd.do_revoke(cfg, reason)

    runner.fail(f"unhandled command {a.command!r}")


if __name__ == "__main__":
    main()
