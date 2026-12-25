"""Retire proven abandoned batch workers without changing gates or parameters.

This deliberately leaves the parent coordinator untouched. Child identities must
come from a complete saved operator capture: a dead parent's current PPID tree
cannot prove that reparented children are absent. No remote death is inferred.

A repair first archives exact inputs and a prepared intent, then fences native
execution with phase=pending and a reserved allowed_host. A failed publication
therefore cannot be resumed. finish_repair() rechecks the pinned intent, dead
owners/children, batch jobs and leases before idempotently publishing it.
The final authority write is the commit point; no writes follow that point.
"""
from contextlib import ExitStack, contextmanager
import copy
import fcntl
import hashlib
import json
from pathlib import Path
import re
import secrets
import socket
import subprocess
import sys
import time

from . import calib_lanes, calib_recovery, config
from .calib_state_io import write_json

BLOCKED_HOST = "__abandoned_repair_incomplete__"
IDENTITY_KEYS = ("host", "pid", "start_ticks", "boot_id")


def _cd():
    # Match the native ops entry point: dispatch still imports calib_session
    # as a script sibling when this API is called via python -c from repo root.
    scripts = str(Path(__file__).resolve().parents[2]/"calibration"/"scripts")
    if scripts not in sys.path:
        sys.path.insert(0, scripts)
    from calibration.scripts import calib_dispatch
    return calib_dispatch


def _sha(raw):
    return hashlib.sha256(raw).hexdigest()


def _read(path):
    raw = path.read_bytes()
    value = json.loads(raw)
    if not isinstance(value, dict):
        raise ValueError("Expected a JSON object")
    return raw, value


def _paths(run, lane):
    if type(run) is not int or run <= 0 or lane not in ("bcin", "bcout", "d5", "hodo"):
        raise ValueError("A positive run and a batch DC/D5 lane are required")
    base = Path(config.OUTPUT_DIR)/"calib"/f"run{run:05d}"/"lanes"/lane
    return base, base/"calib_dispatch_state.json", base/"worker_authority.json"


@contextmanager
def _lock(path, *, sidecar=True):
    target = Path(str(path)+".lock") if sidecar else path
    # Generation leases must already exist; never invent execution evidence.
    with target.open("a" if sidecar else "r") as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError("Native state or generation lease is busy") from None
        try:
            yield
        finally:
            fcntl.flock(stream, fcntl.LOCK_UN)


def _dead(owner):
    if (not isinstance(owner, dict)
            or owner.get("host", "").split(".")[0] != socket.gethostname().split(".")[0]
            or any(not owner.get(k) for k in IDENTITY_KEYS)):
        raise ValueError("Complete same-host owner identity is required")
    if calib_lanes.process_status(owner) != "dead":
        raise ValueError("Owner/child lifetime is alive or unknown")


def _children(identities, complete, owner):
    boot = Path("/proc/sys/kernel/random/boot_id").read_text().strip()
    # A verified host reboot retires every child from the old boot, including
    # processes that were reparented before the worker died.
    if owner.get("boot_id") and owner["boot_id"] != boot:
        for identity in identities:
            _dead(identity)
        return copy.deepcopy(list(identities))
    if complete is not True or not isinstance(identities, (list, tuple)):
        raise ValueError("A complete saved child capture must be explicitly attested")
    for identity in identities:
        _dead(identity)
    return copy.deepcopy(list(identities))


def _independent_dc_sibling(name, run, lane):
    """Recognize only explicit same-run native names for the other DC lane."""
    if lane not in ("bcin", "bcout"):
        return False
    sibling = "bcout" if lane == "bcin" else "bcin"
    # A command-style LSF name may contain both raw input and attempt output.
    # Reject target-lane/D5 tokens anywhere, and conflicting run references.
    forbidden = re.compile(r"(?<![A-Za-z0-9])(?:"+lane+r"(?:tracking)?|d5(?:tracking)?)(?![A-Za-z0-9])", re.I)
    if forbidden.search(name):
        return False
    references = re.findall(r"(?<![A-Za-z0-9])run([0-9]+)(?![0-9])", name, re.I)
    if not references or any(int(value) != run for value in references):
        return False
    number = r"0*"+str(run)
    native = re.compile(
        r"(?<![A-Za-z0-9])(?:"+sibling+r"_run"+number
        +r"|run"+number+r"_"+sibling+r")(?![A-Za-z0-9])", re.I,
    )
    return bool(native.search(name))


def _batch(run, lane):
    result = subprocess.run(
        ["bjobs", "-u", "sryuta", "-noheader", "-o", "jobid stat job_name:256"],
        capture_output=True, text=True, timeout=20, check=False,
    )
    if result.returncode:
        raise ValueError("LSF query failed; refusing repair")
    pattern = re.compile(r"(?<![A-Za-z0-9])run0*"+str(run)+r"(?![0-9])")
    for line in result.stdout.splitlines():
        fields = line.split(None, 2)
        if len(fields) != 3 or not re.fullmatch(r"[0-9]+(?:\[[0-9,-]+\])?", fields[0]):
            raise ValueError("Unknown LSF query output; refusing repair")
        if pattern.search(fields[2]) and fields[1] not in ("DONE", "EXIT"):
            if _independent_dc_sibling(fields[2], run, lane):
                continue
            raise ValueError("Matching run has active or unknown LSF jobs")
    return {"stdout_sha256": _sha(result.stdout.encode()), "checked_at": time.time()}


def _snapshot(run, lane):
    base, sp, ap = _paths(run, lane)
    state_raw, state = _read(sp)
    authority_raw, authority = _read(ap)
    ctx = state.get("worker_execution") or {}
    if (ctx.get("run") != run or ctx.get("lane") != lane
            or any(not isinstance(ctx.get(k), str)
                   or not re.fullmatch(r"[A-Za-z0-9_-]+", ctx[k])
                   for k in ("generation", "execution_id"))
            or any(authority.get(k) != ctx.get(k)
                   for k in ("run", "lane", "generation", "execution_id"))):
        raise ValueError("Current execution and authority do not match")
    ep = base/"executions"/ctx["execution_id"]/"state.json"
    execution_raw, execution = _read(ep)
    # Native gate-waiter flags are written to the canonical mirror outside
    # write_state(). Same-execution prefer_state() also chooses that mirror.
    # Permit only this bookkeeping drift; hold/QA/plan/progress must agree.
    bookkeeping = {"gate_waiter", "gate_waiter_pid", "gate_waiter_owner", "updated_at"}
    semantic_state = {k: v for k, v in state.items() if k not in bookkeeping}
    semantic_execution = {k: v for k, v in execution.items() if k not in bookkeeping}
    if semantic_execution != semantic_state:
        raise ValueError("Canonical and current execution snapshots disagree")
    return base, sp, ap, ep, state, authority, {
        "state_sha256": _sha(state_raw), "authority_sha256": _sha(authority_raw),
        "snapshot_sha256": _sha(execution_raw),
    }, {sp: state_raw, ap: authority_raw, ep: execution_raw}


def _eligible(run, lane, state, authority):
    if lane == "hodo":
        raise ValueError("Use boot-change-only calib_abandoned_hodo API")
    if ((state.get("plan") or {}).get("local") is not False
            or (state.get("plan") or {}).get("auto") is True
            or state.get("approval_mode") == "auto"):
        raise ValueError("Only manual batch plans are eligible; local mode refused")
    if (state.get("run") != run or state.get("finished")
            or any(state.get(k) for k in
                   ("stop_requested", "hold_requested", "approval", "approval_post"))):
        raise ValueError("Explicit stops, holds, approvals or completion must be preserved")
    if authority.get("phase") not in ("active", "stopped"):
        raise ValueError("Authority is pending or unresolved; inspect repair intent")
    owner = authority.get("owner")
    _dead(owner)
    for key in ("worker", "gate_waiter_owner"):
        candidate = state.get(key)
        if candidate and any(candidate.get(k) != owner.get(k) for k in IDENTITY_KEYS):
            raise ValueError("State and authority owners disagree")
    if state.get("status") == "held":
        hold = state.get("hold")
        if (not isinstance(hold, dict) or hold.get("source") not in ("step_gate", "exit_check")
                or hold.get("decision") is not None or not hold.get("id")
                or hold.get("step") != state.get("step")
                or hold.get("index") != state.get("index")):
            raise ValueError("Only an undecided current native gate may be retired")
    elif state.get("status") == "running":
        if state.get("hold"):
            raise ValueError("Running state contains unresolved gate data")
    else:
        raise ValueError("Only abandoned running workers or undecided held gates are eligible")


def _guarded(run, lane, stack):
    base, sp, ap = _paths(run, lane)
    stack.enter_context(_lock(sp))
    stack.enter_context(_lock(ap))
    snap = _snapshot(run, lane)
    generation = snap[4]["worker_execution"]["generation"]
    stack.enter_context(_lock(base/f"execution_{generation}.lock", sidecar=False))
    # Re-read under the lease as well as both state locks.
    return _snapshot(run, lane)


def inspect(run, lane, *, child_identities=(), children_complete=False):
    """Return exact input pins after all safety checks; never change run state."""
    _cd()  # Resolve native publication dependencies before offering an apply pin.
    with ExitStack() as stack:
        snap = _guarded(run, lane, stack)
        state, authority, pin = snap[4:7]
        _eligible(run, lane, state, authority)
        children = _children(child_identities, children_complete, authority["owner"])
        batch = _batch(run, lane)
        _dead(authority["owner"])
        return {"run": run, "lane": lane, "pin": pin, "status": state["status"],
                "child_identities": children, "children_complete": True,
                "batch": batch, "dry_run": True}


def _archive_bytes(path, raw):
    with path.open("xb") as stream:
        stream.write(raw)
        stream.flush()
        import os
        os.fsync(stream.fileno())


def _publish(run, lane, intent, intent_path, ap):
    """The pending authority prevents native execution until the final write."""
    cd = _cd()
    cd.write_state(run, copy.deepcopy(intent["target_state"]), lane=lane)
    current = _snapshot(run, lane)
    if (current[4] != intent["target_state"]
            or _read(current[3])[1] != intent["target_state"]):
        raise ValueError("Native state readback differs; repair remains fenced")
    ready = dict(intent, phase="commit_ready")
    write_json(intent_path, ready)
    # This atomic authority publication is the commit point. Do not write after it.
    write_json(ap, intent["target_authority"])
    return {"run": run, "lane": lane, "status": intent["target_state"]["status"],
            "archive": str(intent_path.parent), "committed": True}


def repair(run, lane, *, expected_pin, child_identities=(), children_complete=False, reason):
    """Apply a pinned inspect result; failed publication remains resume-blocked."""
    if not isinstance(reason, str) or not reason.strip():
        raise ValueError("A repair reason is required")
    _cd()  # Preflight imports before archive, fence or live state mutations.
    with ExitStack() as stack:
        snap = _guarded(run, lane, stack)
        base, sp, ap, ep, state, authority, pin, originals = snap
        if pin != expected_pin:
            raise ValueError("Pinned state/authority/snapshot changed")
        _eligible(run, lane, state, authority)
        children = _children(child_identities, children_complete, authority["owner"])
        batch = _batch(run, lane)
        _dead(authority["owner"])
        target = copy.deepcopy(state)
        for key in ("worker", "gate_waiter", "gate_waiter_pid", "gate_waiter_owner"):
            target.pop(key, None)
        if state["status"] == "running":
            target.update(status="stopped", rc=1, finished=False)
        target["updated_at"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        repair_id = secrets.token_hex(12)
        target["abandoned_repair"] = {"repair_id": repair_id, "reason": reason.strip(),
                                      "previous_status": state["status"]}
        final_authority = dict(authority, phase="stopped",
                               abandoned_repair_id=repair_id)
        archive = base/"abandoned_history"/repair_id
        archive.mkdir(parents=True, exist_ok=False)
        for path, raw in originals.items():
            destination = archive/path.relative_to(base)
            destination.parent.mkdir(parents=True, exist_ok=True)
            _archive_bytes(destination, raw)
        intent = {"schema": 1, "phase": "prepared", "run": run, "lane": lane,
                  "repair_id": repair_id, "pin": pin, "reason": reason.strip(),
                  "child_identities": children, "children_complete": True, "batch": batch,
                  "target_state": target, "target_authority": final_authority,
                  "original_authority": authority}
        intent_path = archive/"intent.json"
        write_json(intent_path, intent)
        # Archive and intent must all succeed before the first live mutation.
        blocked = dict(authority, phase="pending", allowed_host=BLOCKED_HOST,
                       abandoned_repair_id=repair_id, abandoned_intent=str(intent_path))
        write_json(ap, blocked)
        try:
            return _publish(run, lane, intent, intent_path, ap)
        except Exception as error:
            raise RuntimeError(
                "Repair publication incomplete; native resume is fenced. "
                "Inspect archived intent and use finish_repair with its exact SHA256"
            ) from error


def finish_repair(run, lane, *, intent_path, expected_intent_sha,
                  child_identities, children_complete=False):
    """Idempotently finish a partially published intent after fresh safety checks."""
    _cd()  # A dependency failure must leave even an existing fence untouched.
    base, sp, ap = _paths(run, lane)
    intent_path = Path(intent_path)
    resolved = intent_path.resolve()
    if (resolved.name != "intent.json"
            or not resolved.is_relative_to((base/"abandoned_history").resolve())):
        raise ValueError("Intent is outside the native repair archive")
    with ExitStack() as stack:
        stack.enter_context(_lock(sp))
        stack.enter_context(_lock(ap))
        raw, intent = _read(intent_path)
        if _sha(raw) != expected_intent_sha or intent.get("run") != run or intent.get("lane") != lane:
            raise ValueError("Pinned repair intent changed")
        authority_raw, authority = _read(ap)
        original = intent["original_authority"]
        ctx = intent["target_state"]["worker_execution"]
        stack.enter_context(_lock(base/f"execution_{ctx['generation']}.lock", sidecar=False))
        if (authority.get("phase") != "pending" or authority.get("allowed_host") != BLOCKED_HOST
                or authority.get("abandoned_repair_id") != intent["repair_id"]
                or any(authority.get(k) != original.get(k)
                       for k in ("run", "lane", "generation", "execution_id", "owner"))):
            raise ValueError("Repair fence/authority changed")
        for key, rel in (("state_sha256", "calib_dispatch_state.json"),
                         ("authority_sha256", "worker_authority.json"),
                         ("snapshot_sha256", f"executions/{ctx['execution_id']}/state.json")):
            if _sha((intent_path.parent/rel).read_bytes()) != intent["pin"][key]:
                raise ValueError("Archived original changed")
        for path, key in ((sp, "state_sha256"),
                          (base/"executions"/ctx["execution_id"]/"state.json", "snapshot_sha256")):
            value_raw, value = _read(path)
            if _sha(value_raw) != intent["pin"][key] and value != intent["target_state"]:
                raise ValueError("Live state changed outside the incomplete repair")
        _dead(original["owner"])
        children = _children(child_identities, children_complete, original["owner"])
        if children != intent["child_identities"]:
            raise ValueError("Child capture changed")
        _batch(run, lane)
        return _publish(run, lane, intent, intent_path, ap)
