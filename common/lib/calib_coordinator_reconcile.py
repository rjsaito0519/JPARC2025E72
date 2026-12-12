"""Explicit local reconciliation of a stopped, ownerless legacy coordinator.

Only the parent mirror changes. Lane state, authorities, approvals, parameters,
and jobs remain untouched. An operator-supplied process capture is an explicit
coverage assertion; this code proves fresh absence of its PIDs, not completeness
of a historical process tree or death of remote/unlisted children.
"""
from contextlib import ExitStack, contextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import secrets
import socket
import time

from . import calib_lanes, calib_recovery, config
from .calib_state_io import write_json


def _sha(raw):
    return hashlib.sha256(raw).hexdigest()


def _record(path):
    raw = path.read_bytes()
    data = json.loads(raw)
    if not isinstance(data, dict):
        raise ValueError(f"Invalid object: {path}")
    return raw, data


@contextmanager
def _lock(path, *, sidecar=True):
    """Same native sidecar, always nonblocking to avoid lock-order deadlocks."""
    target = Path(str(path)+".lock") if sidecar else path
    if sidecar:
        target.parent.mkdir(parents=True, exist_ok=True)
    try:
        with target.open("a" if sidecar else "r") as stream:
            try:
                fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise ValueError(f"Busy native lock: {target}") from None
            yield
    except OSError as error:
        raise ValueError(f"Cannot lock native path: {target}: {error}") from None


def _absent(pid):
    if type(pid) is not int or pid <= 1:
        raise ValueError("A process proof requires integer PIDs > 1")
    if calib_lanes._process_snapshot(pid) is not None:
        raise ValueError(f"Process PID {pid} is present; reconciliation refused")
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return
    except PermissionError:
        raise ValueError(f"Process PID {pid} is not verifiably absent") from None
    raise ValueError(f"Process PID {pid} is present or unknown")


def _owner_dead(owner, host, boot):
    if (not isinstance(owner, dict) or owner.get("host", "").split(".")[0] != host
            or owner.get("boot_id") != boot or not str(owner.get("start_ticks") or "").isdigit()):
        raise ValueError("Lane owner requires current local host, boot_id and start_ticks")
    _absent(owner.get("pid"))
    if calib_lanes.process_status(owner) != "dead":
        raise ValueError("Recorded worker lifetime is not verifiably dead")


def _capture(path, coordinator_pid):
    raw = Path(path).read_bytes()
    rows = json.loads(raw)
    if not isinstance(rows, list) or not rows:
        raise ValueError("Process proof must be a nonempty captured PID/PPID list")
    mapping = {}
    for row in rows:
        if (not isinstance(row, dict) or row.get("known") is not True
                or type(row.get("pid")) is not int or row["pid"] <= 1
                or type(row.get("ppid")) is not int or row["ppid"] < 0
                or row["pid"] in mapping):
            raise ValueError("Process capture has unknown, invalid or duplicate PID identities")
        mapping[row["pid"]] = row["ppid"]
    if coordinator_pid not in mapping:
        raise ValueError("--dead-pid is not in the operator-supplied process capture")
    for pid in mapping:
        _absent(pid)
    return raw, mapping


def _descends(pid, ancestor, mapping):
    seen = set()
    while pid in mapping and pid not in seen:
        if pid == ancestor:
            return True
        seen.add(pid)
        pid = mapping[pid]
    return False


def reconcile(run, *, dead_pid, expected_parent_sha, reason, process_proof, dry_run=False):
    """Pin and stop only a dead local coordinator after explicit operator proof."""
    run = int(run)
    if run < 1 or not re.fullmatch(r"[0-9a-f]{64}", str(expected_parent_sha or "")):
        raise ValueError("reconcile requires run and exact raw parent-state SHA256")
    if not reason or not str(reason).strip() or not process_proof:
        raise ValueError("reconcile requires --reason and --process-proof")
    host = socket.gethostname().split(".")[0]
    boot = Path("/proc/sys/kernel/random/boot_id").read_text().strip()
    if not boot:
        raise ValueError("Current boot identity is unavailable")
    base = Path(config.OUTPUT_DIR)/"calib"/f"run{run:05d}"
    parent_path = base/"calib_dispatch_state.json"
    raw_before, preliminary = _record(parent_path)
    plan = preliminary.get("plan") or {}
    if not isinstance(plan, dict) or plan.get("local") is not True or plan.get("auto"):
        raise ValueError("Only a manual local coordinator can be reconciled")
    lanes = set()
    for row in plan.get("steps") or []:
        if not isinstance(row, dict) or not row.get("name"):
            raise ValueError("Invalid coordinator plan")
        lane = calib_lanes.lane_of_step({row["name"]: row.get("opts") or {}})
        if not lane:
            raise ValueError("Coordinator plan has an unknown lane")
        lanes.add(lane)
    if not lanes or set(preliminary.get("lanes") or {}) != lanes:
        raise ValueError("Coordinator lane map does not match configured plan")
    ordered = sorted(lanes)
    state_paths = {lane: base/"lanes"/lane/"calib_dispatch_state.json" for lane in ordered}
    authority_paths = {lane: base/"lanes"/lane/"worker_authority.json" for lane in ordered}
    proof_bytes, mapping = _capture(process_proof, dead_pid)
    snapshots = {}
    lane_evidence = {}
    with ExitStack() as stack:
        # All locks are nonblocking; a concurrent native operation causes retry.
        stack.enter_context(_lock(parent_path))
        for lane in ordered:
            stack.enter_context(_lock(state_paths[lane]))
        for lane in ordered:
            stack.enter_context(_lock(authority_paths[lane]))
        raw, parent = _record(parent_path)
        if _sha(raw) != expected_parent_sha or raw != raw_before:
            raise ValueError("Parent state changed; inspect and pin its current SHA256")
        running_stop = parent.get("status") == "running" and parent.get("stop_requested") is True
        stopped_repeat = parent.get("status") == "stopped" and parent.get("stop_requested") is False
        if (parent.get("run") != run or parent.get("mode") != "lane_coordinator"
                or not (running_stop or stopped_repeat)
                or parent.get("finished") or any(parent.get(k) for k in
                    ("hold", "hold_requested", "approval", "approval_post", "gate_waiter"))):
            raise ValueError("Parent must be an unfinished stop-requested coordinator or a proven prior reconciliation")
        previous_proof = parent.get("coordinator_reconcile")
        if stopped_repeat:
            expected = {"run": run, "host": host, "boot_id": boot, "coordinator_pid": dead_pid,
                        "capture_path": str(Path(process_proof).resolve()), "capture_sha256": _sha(proof_bytes),
                        "reason": str(reason).strip(), "dry_run": False,
                        "checked_absent_pids": sorted(mapping),
                        "capture_coverage": "operator_confirmed_complete_local_group_no_unlisted_or_remote_jobs"}
            if not isinstance(previous_proof, dict) or any(previous_proof.get(k) != v for k, v in expected.items()):
                raise ValueError("Stopped parent lacks matching prior native reconciliation proof")
            archive = Path(previous_proof.get("archive") or "")
            if (not archive.resolve().is_relative_to((base/"coordinator_reconcile_history").resolve())
                    or not archive.is_dir()):
                raise ValueError("Prior reconciliation archive is unavailable or outside this run")
            _, archived_proof = _record(archive/"proof.json")
            if (archived_proof != previous_proof
                    or (archive/"operator_process_capture.json").read_bytes() != proof_bytes
                    or _sha((archive/"calib_dispatch_state.json").read_bytes()) != previous_proof.get("parent_sha256")):
                raise ValueError("Prior reconciliation proof/archive does not match")
        recorded_parent_owner = parent.get("worker") or parent.get("owner")
        if recorded_parent_owner:
            _owner_dead(recorded_parent_owner, host, boot)
            if recorded_parent_owner.get("pid") != dead_pid:
                raise ValueError("--dead-pid differs from recorded coordinator owner")
        if parent.get("pid") is not None and parent["pid"] != dead_pid:
            raise ValueError("--dead-pid differs from recorded coordinator PID")
        for directory in (base/"lanes").iterdir():
            if directory.is_dir() and directory.name not in lanes and any(directory.iterdir()):
                raise ValueError("An unconfigured lane has artifacts")
        snapshots[parent_path] = raw
        for lane in ordered:
            lane_base = state_paths[lane].parent
            state_path, authority_path = state_paths[lane], authority_paths[lane]
            if not state_path.exists() and not authority_path.exists():
                # Native coordinator may mark dependency-waiting D5 stopped
                # without ever launching it. Sidecar lock files are not work.
                artifacts = [p for p in lane_base.iterdir() if p.name not in
                             ("calib_dispatch_state.json.lock", "worker_authority.json.lock")]
                if lane != "d5" or parent["lanes"].get(lane) not in ("pending", "stopped") or artifacts:
                    raise ValueError(f"Lane {lane} has missing or unknown execution evidence")
                lane_evidence[lane] = {"status": "never_started_no_artifacts"}
                continue
            state_raw, state = _record(state_path)
            authority_raw, authority = _record(authority_path)
            snapshots[state_path], snapshots[authority_path] = state_raw, authority_raw
            if (state.get("run") != run or state.get("status") not in ("running", "stopped")
                    or state.get("finished") or any(state.get(k) for k in
                        ("hold", "hold_requested", "approval", "approval_post", "gate_waiter"))
                    or (state["status"] == "running" and state.get("stop_requested") is not True)):
                raise ValueError(f"Lane {lane} is held, complete, not stopped/requested, or unknown")
            ctx = state.get("worker_execution") or {}
            if (not isinstance(ctx, dict) or ctx.get("run") != run or ctx.get("lane") != lane
                    or not all(isinstance(ctx.get(k), str) and re.fullmatch(r"[a-zA-Z0-9_-]+", ctx[k])
                               for k in ("generation", "execution_id"))
                    or any(authority.get(k) != ctx.get(k) for k in ("run", "lane", "generation", "execution_id"))
                    or authority.get("phase") not in ("active", "stopped")):
                raise ValueError(f"Lane {lane} execution/authority identity is incomplete or changed")
            owner = authority.get("owner")
            _owner_dead(owner, host, boot)
            if state.get("worker") and state["worker"] != owner:
                raise ValueError(f"Lane {lane} state and authority owners disagree")
            if owner["pid"] not in mapping or not _descends(owner["pid"], dead_pid, mapping):
                raise ValueError(f"Lane {lane} worker is outside the confirmed coordinator capture")
            leases = sorted(lane_base.glob("execution_*.lock"))
            current = lane_base/f"execution_{ctx['generation']}.lock"
            if current not in leases:
                raise ValueError(f"Lane {lane} is missing its native generation lease")
            for lease in leases:
                stack.enter_context(_lock(lease, sidecar=False))
            lane_evidence[lane] = {"status": state["status"], "worker": owner,
                                   "worker_execution": ctx, "leases": [str(p) for p in leases],
                                   "process_check": "recorded_local_lifetime_dead_and_pid_absent"}
        # Fresh PID and raw-file checks immediately before archive/publication.
        for pid in mapping:
            _absent(pid)
        if Path(process_proof).read_bytes() != proof_bytes:
            raise ValueError("Operator process capture changed")
        for path, original in snapshots.items():
            if path.read_bytes() != original:
                raise ValueError(f"Native state changed despite locks: {path}")
        normalized_lanes = dict(parent["lanes"])
        for lane, evidence in lane_evidence.items():
            if evidence["status"] == "never_started_no_artifacts":
                normalized_lanes[lane] = "pending"
        proof = {"run": run, "host": host, "boot_id": boot, "reason": str(reason).strip(),
                 "parent_status_before": parent["status"], "normalized_parent_lanes": normalized_lanes,
                 "previous_reconciliation_archive": previous_proof.get("archive") if stopped_repeat else None,
                 "parent_sha256": expected_parent_sha, "coordinator_pid": dead_pid,
                 "coordinator_pid_provenance": "recorded_owner" if recorded_parent_owner else
                     "operator_confirmed_capture_not_stored_in_parent_state",
                 "capture_path": str(Path(process_proof).resolve()), "capture_sha256": _sha(proof_bytes),
                 "capture_coverage": "operator_confirmed_complete_local_group_no_unlisted_or_remote_jobs",
                 "checked_absent_pids": sorted(mapping), "lanes": lane_evidence,
                 "source_sha256": {str(path.relative_to(base)): _sha(raw) for path, raw in snapshots.items()},
                 "dry_run": bool(dry_run)}
        if dry_run:
            return proof
        archive = base/"coordinator_reconcile_history"/(time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())+
                                                        "_"+secrets.token_hex(4))
        archive.mkdir(parents=True)
        for path, original in snapshots.items():
            destination = archive/path.relative_to(base)
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(original)
        (archive/"operator_process_capture.json").write_bytes(proof_bytes)
        proof.update(archive=str(archive), reconciled_epoch=time.time())
        write_json(archive/"proof.json", proof)
        updated = dict(parent, status="stopped", finished=False, stop_requested=False,
                       lanes=normalized_lanes, coordinator_reconcile=proof, updated_at=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
        write_json(parent_path, updated)
        return proof


def refresh_live_parent(run, *, dry_run=False):
    """Refresh a stale parent mirror only from fenced, live lane checkpoints.

    This never starts/stops workers or changes lane data. A running lane must
    have matching active authority, a fresh owner heartbeat, and a held native
    generation lease before it can make the parent appear running.
    """
    from calibration.scripts import calib_dispatch as cd
    from . import calib_approval

    run = int(run)
    if run < 1:
        raise ValueError("run must be positive")
    base = Path(config.OUTPUT_DIR)/"calib"/f"run{run:05d}"
    parent_path = base/"calib_dispatch_state.json"
    if not parent_path.is_file():
        raise ValueError("Coordinator parent state is missing")

    def configured_lanes(parent):
        plan = parent.get("plan") or {}
        if not isinstance(plan, dict) or not isinstance(plan.get("steps"), list):
            raise ValueError("Coordinator has no saved plan")
        lanes = set()
        for row in plan["steps"]:
            if not isinstance(row, dict) or not row.get("name"):
                raise ValueError("Invalid saved coordinator plan")
            lane = calib_lanes.lane_of_step({row["name"]: row.get("opts") or {}})
            if not lane:
                raise ValueError("Saved coordinator plan contains an unknown lane")
            lanes.add(lane)
        if not lanes or set(parent.get("lanes") or {}) != lanes:
            raise ValueError("Coordinator lane map does not match the saved plan")
        return sorted(lanes)

    _, initial = _record(parent_path)
    lanes = configured_lanes(initial)
    state_paths = {lane: base/"lanes"/lane/"calib_dispatch_state.json" for lane in lanes}
    authority_paths = {lane: base/"lanes"/lane/"worker_authority.json" for lane in lanes}
    with ExitStack() as locks:
        locks.enter_context(_lock(parent_path))
        for lane in lanes:
            if state_paths[lane].is_file():
                locks.enter_context(_lock(state_paths[lane]))
            if authority_paths[lane].is_file():
                locks.enter_context(_lock(authority_paths[lane]))
        raw_parent, parent = _record(parent_path)
        if _sha(raw_parent) != _sha(parent_path.read_bytes()):
            raise ValueError("Coordinator changed while acquiring native locks")
        if (parent.get("run") != run or parent.get("mode") != "lane_coordinator"
                or parent.get("finished") or parent.get("stop_requested")
                or parent.get("hold_requested") or parent.get("hold")
                or parent.get("gate_waiter")
                or parent.get("status") not in {"stopped", "running"}):
            raise ValueError("Parent is not an unfinished, unheld coordinator eligible for refresh")
        if configured_lanes(parent) != lanes:
            raise ValueError("Saved plan changed while refreshing")

        statuses = {}
        live = {}
        for lane in lanes:
            state_path = state_paths[lane]
            if not state_path.is_file():
                old = str((parent.get("lanes") or {}).get(lane) or "")
                folder = state_path.parent
                artifacts = []
                if folder.is_dir():
                    artifacts = [item.name for item in folder.iterdir() if item.name not in
                                 ("calib_dispatch_state.json.lock", "worker_authority.json.lock")]
                if lane != calib_lanes.LANE_D5 or old not in {"pending", "stopped"} or artifacts:
                    raise ValueError(f"Lane {lane} lacks a checkpoint and is not a proven unstarted D5")
                statuses[lane] = "pending"
                continue
            try:
                state = json.loads(state_path.read_text())
            except (OSError, ValueError) as error:
                raise ValueError(f"Unreadable lane state {lane}: {error}") from error
            if not isinstance(state, dict) or state.get("run") != run:
                raise ValueError(f"Invalid lane state for {lane}")
            status = calib_approval.effective_status(state) or state.get("status")
            status = str(status or "")
            if status == "running":
                context = state.get("worker_execution") or {}
                authority = _record(authority_paths[lane])[1]
                owner = authority.get("owner") or {}
                if (context.get("run") != run or context.get("lane") != lane
                        or context.get("execution_id") != authority.get("execution_id")
                        or context.get("generation") != authority.get("generation")
                        or authority.get("phase") != "active" or not owner):
                    raise ValueError(f"Running lane {lane} lacks matching active execution authority")
                inspected = calib_recovery.inspect_worker(run, lane)
                if (inspected.get("authority_phase") != "active"
                        or inspected.get("heartbeat_status") != "active"
                        or inspected.get("owner") != owner
                        or float(inspected.get("heartbeat_age_seconds", 1e99)) > 120.):
                    raise ValueError(f"Running lane {lane} lacks a fresh matching heartbeat")
                if (owner.get("host", "").split(".")[0] == socket.gethostname().split(".")[0]
                        and calib_lanes.process_status(owner) != "alive"):
                    raise ValueError(f"Local owner for running lane {lane} is not alive")
                lease_path = base/"lanes"/lane/f"execution_{context['generation']}.lock"
                if not lease_path.is_file():
                    raise ValueError(f"Running lane {lane} has no generation lease")
                with lease_path.open("r+") as lease:
                    try:
                        fcntl.flock(lease.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
                    except BlockingIOError:
                        pass
                    else:
                        fcntl.flock(lease.fileno(), fcntl.LOCK_UN)
                        raise ValueError(f"Running lane {lane} does not hold its generation lease")
                live[lane] = context.get("execution_id")
            elif status not in {"approved", "awaiting_final_approval", "done", "stopped", "held", "failed", "pending"}:
                raise ValueError(f"Lane {lane} has unsupported status {status!r}")
            statuses[lane] = status

        if not live:
            raise ValueError("No fenced live lane found; parent refresh would be speculative")
        result = {
            "run": run, "dry_run": bool(dry_run), "old_status": parent.get("status"),
            "old_lanes": parent.get("lanes"), "new_status": "running",
            "new_lanes": statuses, "verified_live_executions": live,
        }
        if dry_run:
            return result

        stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())+"_"+secrets.token_hex(4)
        archive = base/"coordinator_parent_refresh_history"/stamp
        archive.mkdir(parents=True, mode=0o700)
        (archive/"calib_dispatch_state.json").write_bytes(raw_parent)
        previous_reason = parent.get("reason")
        parent.update(status="running", finished=False, lanes=statuses,
                      updated_at=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                      last_parent_refresh={
                          "at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                          "archive": str(archive), "verified_live_executions": live,
                          "previous_status": result["old_status"],
                          "previous_reason": previous_reason,
                      })
        parent.pop("reason", None)
        cd.write_state(run, parent, lane="")
        result.update(status="refreshed", archive=str(archive))
        return result
