"""Explicit lost-node recovery and execution fencing; timeouts never prove death."""
from __future__ import annotations

from contextlib import contextmanager, ExitStack
from pathlib import Path
import fcntl
import hashlib
import json
import os
import secrets
import re
import socket
import time

from . import config
from .calib_state_io import locked_path, write_json

ENV = "E72_CALIB_EXECUTION"
LANES = ("hodo", "bcin", "bcout", "d5")


def folder(run, lane):
    if lane not in LANES:
        raise ValueError("A calibration lane is required")
    return Path(config.OUTPUT_DIR)/"calib"/f"run{int(run):05d}"/"lanes"/lane


def load(path):
    path = Path(path)
    if not path.exists():
        return {}
    data = json.loads(path.read_text())
    if not isinstance(data, dict):
        raise ValueError(f"Invalid recovery record: {path.name}")
    return data


def authority(run, lane):
    return load(folder(run, lane)/"worker_authority.json")


def context():
    raw = os.environ.get(ENV)
    return json.loads(raw) if raw else None


def assert_current(run=None, lane=None):
    ctx = context()
    if ctx:
        record = authority(ctx["run"], ctx["lane"])
        if (record.get("generation") != ctx["generation"]
                or record.get("execution_id") != ctx["execution_id"]
                or record.get("phase") != "active"):
            raise RuntimeError("Calibration execution was superseded; no further writes permitted")
    elif run is not None and lane is not None:
        record = authority(run, lane)
        host = socket.gethostname().split(".")[0]
        if host in record.get("revoked_hosts", []) and record.get("allowed_host") != host:
            raise RuntimeError(f"Calibration host {host} was retired for run{int(run):05d}/{lane}")
    return ctx


def heartbeat_path(run, lane, default):
    ctx = context()
    if ctx and int(ctx["run"]) == int(run) and ctx["lane"] == lane:
        return folder(run, lane)/"executions"/ctx["execution_id"]/"worker_heartbeat.json"
    if lane in LANES:
        owner = authority(run, lane).get("owner") or {}
        if owner.get("heartbeat"):
            path = Path(owner["heartbeat"])
            if path.resolve().is_relative_to(folder(run, lane).resolve()):
                return path
    return Path(default)


@contextmanager
def execution(run, lane):
    """One worker per generation. Only explicit recovery rotates a generation."""
    base = folder(run, lane)
    path = base/"worker_authority.json"
    base.mkdir(parents=True, exist_ok=True)
    previous = os.environ.get(ENV)
    previous_nodes = os.environ.get("E72_LOCAL_NODES")
    with locked_path(path):
        record = load(path)
        if not record:
            record = {"schema": 1, "generation": secrets.token_hex(12), "phase": "stopped"}
        host = socket.gethostname().split(".")[0]
        if host in record.get("revoked_hosts", []) and record.get("allowed_host") != host:
            raise RuntimeError(f"Calibration host {host} was retired for run{int(run):05d}/{lane}")
        if record.get("phase") == "pending" and record.get("allowed_host") != host:
            raise RuntimeError("Recovery is reserved for a different host")
        lease = (base/f"execution_{record['generation']}.lock").open("a+")
        try:
            fcntl.flock(lease.fileno(), fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BaseException:
            lease.close()
            raise
        ctx = {"run": int(run), "lane": lane, "generation": record["generation"],
               "execution_id": secrets.token_hex(12)}
        os.environ[ENV] = json.dumps(ctx, separators=(",", ":"))
        nodes = (record.get("recovery") or {}).get("local_nodes")
        if nodes and not os.environ.get("E72_LOCAL_NODES"):
            os.environ["E72_LOCAL_NODES"] = nodes
        from . import calib_lanes
        record.update(ctx, owner=calib_lanes.process_identity(run), phase="active", allowed_host=host)
        write_json(path, record)
    try:
        yield ctx
    finally:
        try:
            with locked_path(path):
                current = load(path)
                if (current.get("execution_id") == ctx["execution_id"] and current.get("generation") == ctx["generation"]):
                    current["phase"] = "stopped"
                    write_json(path, current)
        finally:
            if previous is None:
                os.environ.pop(ENV, None)
            else:
                os.environ[ENV] = previous
            if previous_nodes is None:
                os.environ.pop("E72_LOCAL_NODES", None)
            else:
                os.environ["E72_LOCAL_NODES"] = previous_nodes
            fcntl.flock(lease.fileno(), fcntl.LOCK_UN)
            lease.close()


def stamp_state(path, payload):
    ctx = assert_current()
    result = dict(payload)
    saved_ctx = ctx or result.get("worker_execution")
    if saved_ctx and Path(path).parent == folder(saved_ctx["run"], saved_ctx["lane"]):
        record = authority(saved_ctx["run"], saved_ctx["lane"])
        if (record.get("execution_id") == saved_ctx["execution_id"]
                and record.get("generation") == saved_ctx["generation"]):
            result["worker_execution"] = saved_ctx
            write_json(folder(saved_ctx["run"], saved_ctx["lane"])/"executions"/saved_ctx["execution_id"]/"state.json", result)
    return result


def prefer_state(path, payload):
    """An old pre-fencing worker may only replace the legacy mirror, not this copy."""
    path = Path(path)
    if path.name != "calib_dispatch_state.json" or path.parent.parent.name != "lanes":
        return payload
    lane = path.parent.name
    try:
        run = int(path.parent.parent.parent.name.removeprefix("run"))
        record = authority(run, lane)
        eid = record.get("execution_id")
        if eid and (payload.get("worker_execution") or {}).get("execution_id") != eid:
            saved = load(folder(run, lane)/"executions"/eid/"state.json")
            if (saved.get("worker_execution") or {}).get("execution_id") == eid:
                return saved
    except (ValueError, KeyError):
        pass
    return payload


def retire_jobs(job_dirs, archive, *, allowed_runs=None, lane=None):
    root = (Path(config.WORK_DIR)/"runmanager_local").resolve()
    for number, entry in enumerate(job_dirs):
        path = Path(entry).resolve()
        if path.parent != root or not path.name.startswith(("hodo_run", "bcin_run", "bcout_run", "d5_run")):
            raise ValueError("Only an explicit runmanager_local attempt directory can be retired")
        match = re.match(r"(hodo|bcin|bcout|d5)_run(\d+)_", path.name)
        if (not match or (lane and match[1] != lane)
                or (allowed_runs is not None and int(match[2]) not in allowed_runs)):
            raise ValueError("Retired attempt does not belong to this lane/group")
        for script in path.glob("*/run.sh"):
            if "hadd " in script.read_text() and not (script.parent/"rc").exists():
                raise RuntimeError("An unfinished ROOT merge must be resolved before takeover")
        env = path/"env.sh"
        original = env.read_bytes()
        backup = Path(archive)/f"retired_env_{number}.sh"
        backup.write_bytes(original)
        backup.chmod(0o600)
        # Existing segments can finish their private files; no new job/merge can
        # be launched by the old controller from this retired attempt.
        prefix = b"# E72 retired calibration attempt; operator-authorized takeover\nexit 125\n"
        temporary = env.with_name(env.name+".retired."+secrets.token_hex(4))
        temporary.write_bytes(prefix+original)
        temporary.chmod(0o600)
        os.replace(temporary, env)
        write_json(path/"e72_retired.json", {"archive": str(archive), "at_epoch": time.time()})


def phc_checkpoint(run, lane, state, group=None):
    """An update may precede its scoring decode: restart from the last scored input."""
    if lane != "hodo" or state.get("step") != "hodo_hdphc":
        return None
    steps = (state.get("plan") or {}).get("steps") or []
    options = dict(state.get("opts") or {})
    if state.get("index", -1) in range(len(steps)):
        options = dict((steps[state["index"]] or {}).get("opts") or {}, **options)
    round_i = options.get("hdphc_round")
    if not round_i:
        return None
    from . import hodo_group
    rounds = ((hodo_group.group_dir(group["name"]) if group else
               Path(config.OUTPUT_DIR)/"calib"/f"run{run:05d}")/"hdphc_rounds")
    journal = rounds/"journal.jsonl"
    entries = [json.loads(line) for line in journal.read_text().splitlines() if line.strip()]
    if any(int(row["round"]) >= int(round_i) for row in entries):
        raise ValueError("Interrupted round already has a score; review it instead of recomputing")
    expected = int(round_i)-1
    entry = next((row for row in entries if int(row["round"]) == expected and row.get("ok")), None)
    if entry is None:
        raise ValueError("No completed PHC checkpoint before the interrupted round")
    # Plan/session particle is authoritative; snapshot name also fixes the suffix.
    candidates = list((rounds/f"round_{expected:02d}").glob(f"HodoPHCParam_run{run:05d}_*"))
    if len(candidates) != 1:
        raise ValueError("PHC checkpoint parameter is missing or ambiguous")
    source = candidates[0]
    sha = hashlib.sha256(source.read_bytes()).hexdigest()
    if not sha.startswith(str(entry.get("param_sha") or "!")):
        raise ValueError("PHC checkpoint does not match its journal hash")
    target = Path(config.PARAM_DIR)/"HDPHC"/config.SUB_DIR/source.name
    return {"round": expected, "restart_round": int(round_i), "source": str(source),
            "target": str(target), "sha256": sha}


def _parameter_paths(run, lane):
    kinds = ("HDPRM", "HDPHC", "USER") if lane == "hodo" else ("DCGEO", "DCTDC", "DCDRFT", "TM")
    return sorted({
        path
        for kind in kinds
        for path in (Path(config.PARAM_DIR)/kind/config.SUB_DIR).glob(f"*run{run:05d}*")
        if path.is_file() and not path.name.endswith(".lock")
    })


def _is_undecided_step_gate_waiter(run, lane, state, from_host):
    hold = state.get("hold")
    if (lane != "hodo" or state.get("status") != "held"
            or not isinstance(hold, dict)
            or hold.get("source") != "step_gate"
            or hold.get("decision") is not None
            or hold.get("rc") != 0
            or hold.get("lane") != lane
            or hold.get("step") != state.get("step")
            or hold.get("index") != state.get("index")
            or not state.get("gate_waiter")
            or state.get("stop_requested")
            or state.get("hold_requested")):
        return False

    waiter_owner = state.get("gate_waiter_owner")
    record = authority(run, lane)
    owner = record.get("owner") or {}
    heartbeat_path = owner.get("heartbeat")
    if (record.get("phase") != "active" or not waiter_owner or waiter_owner != owner
            or str(owner.get("host") or "").split(".")[0] != str(from_host).split(".")[0]
            or not heartbeat_path):
        return False
    try:
        heartbeat = load(heartbeat_path)
    except (OSError, ValueError):
        return False
    if heartbeat.get("status") != "active" or heartbeat.get("owner") != owner:
        return False

    hold_id = str(hold.get("id") or "")
    if not hold_id:
        return False
    from calibration.scripts import calib_dispatch as cd
    journal = cd.hold_journal_path(run)
    if not journal.is_file():
        return False
    try:
        events = [json.loads(line) for line in journal.read_text().splitlines() if line.strip()]
    except (OSError, json.JSONDecodeError):
        return False
    if any(not isinstance(event, dict) for event in events):
        return False
    related = [event for event in events if str(event.get("hold_id") or "") == hold_id]
    return bool(related and related[-1].get("event") == "hold" and not related[-1].get("action"))


def recover_lane(cfg, lane, *, from_host, assume_host_down, expected_owner_sha, reason,
                 job_dirs=(), min_stale_seconds=120.0, dry_run=False):
    """Record an operator assumption, not a fabricated process-death check."""
    if not assume_host_down or not reason:
        raise ValueError("recover requires --assume-host-down and --reason")
    if cfg.get("auto"):
        raise ValueError("Recovery preserves manual approval; auto mode is refused")
    from calibration.scripts import calib_dispatch as cd
    from . import calib_lanes
    from .param import exclusive_param_lock
    run = int(cfg["run"])
    if not lane or from_host.split(".")[0] == socket.gethostname().split(".")[0]:
        raise ValueError("recover is for a named remote lane; use normal local stop/rewind otherwise")
    base = folder(run, lane)
    state_path = cd.state_path(run, lane=lane)
    record_path = base/"worker_authority.json"
    parent_state_path = cd.state_path(run, lane="")
    other_state_paths = [
        cd.state_path(run, lane=other)
        for other in LANES if other != lane and cd.state_path(run, lane=other).is_file()
    ]
    coexisting_gate_waiters = []
    with ExitStack() as state_locks:
        state_locks.enter_context(locked_path(state_path))
        state_locks.enter_context(locked_path(record_path))
        if parent_state_path.is_file():
            state_locks.enter_context(locked_path(parent_state_path))
        for other_path in sorted(other_state_paths, key=str):
            state_locks.enter_context(locked_path(other_path))
        parent_state = cd.read_state(run, lane="")
        if (parent_state and parent_state.get("status") not in ("stopped", "done")):
            raise ValueError("Parent coordinator is active or unresolved")
        state = cd.read_state(run, lane=lane)
        hb_path = calib_lanes.worker_heartbeat_path(run) if calib_lanes.active_lane() == lane else base/"worker_heartbeat.json"
        previous_authority = load(record_path)
        if (previous_authority.get("owner") or {}).get("heartbeat"):
            hb_path = Path(previous_authority["owner"]["heartbeat"])
        heartbeat = load(hb_path)
        owner = heartbeat.get("owner") or {}
        pin = hashlib.sha256(json.dumps(owner, sort_keys=True).encode()).hexdigest()
        if pin != expected_owner_sha or owner.get("host", "").split(".")[0] != from_host.split(".")[0]:
            raise ValueError("Worker identity changed; inspect and pin the current owner")
        if not state or state.get("status") != "running" or not state.get("stop_requested"):
            raise ValueError("Request a normal lane stop first; recovery requires running+stop_requested")
        if heartbeat.get("status") != "active" or time.time()-float(heartbeat.get("epoch", 0)) < min_stale_seconds:
            raise ValueError("Worker heartbeat is not stale; takeover refused")
        target_params = {path.resolve() for path in _parameter_paths(run, lane)}
        for other in LANES:
            if other == lane:
                continue
            other_state = cd.read_state(run, lane=other)
            if not other_state or other_state.get("status") not in ("running", "held"):
                continue
            # Only a confirmed, undecided Hodo gate waiter may coexist with a
            # DC takeover; it is not running a step and its state stays locked.
            if not _is_undecided_step_gate_waiter(run, other, other_state, from_host):
                raise ValueError(f"Another lane {other} is active")
            overlap = target_params.intersection(
                path.resolve() for path in _parameter_paths(run, other)
            )
            if overlap:
                raise ValueError(
                    f"Held {other} step gate shares parameters with {lane}: "
                    + ", ".join(sorted(path.name for path in overlap))
                )
            hold = other_state["hold"]
            coexisting_gate_waiters.append({
                "lane": other, "hold_id": hold.get("id"), "step": hold.get("step"),
                "index": hold.get("index"), "owner": other_state.get("gate_waiter_owner"),
            })
        cd.require_resume_plan(cd.cfg_for_lane_resume(cfg, lane), state)
        if not previous_authority and not job_dirs:
            raise ValueError("A legacy worker requires explicit obsolete --retire-job-dir paths")
        allowed_runs = {run}
        group = None
        if lane == "hodo":
            from . import hodo_group
            for row in (state.get("plan") or {}).get("steps") or []:
                path = (row.get("opts") or {}).get("group_config") if isinstance(row, dict) else None
                if path:
                    group = hodo_group.load_group(path)
                    allowed_runs.update(group["runs"])
        checkpoint = phc_checkpoint(run, lane, state, group)
        if dry_run:
            return {"owner": owner, "assumption": "operator_assumed_host_down",
                    "phc_checkpoint": checkpoint, "will_resume": False}
        archive = base/"recovery_history"/(time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())+"_"+secrets.token_hex(4))
        archive.mkdir(parents=True, mode=0o700)
        write_json(archive/"state.json", state)
        write_json(archive/"heartbeat.json", heartbeat)
        write_json(archive/"authority.json", previous_authority)
        suffix = "K" if cfg.get("kaon") else "Pi"
        params = _parameter_paths(run, lane)
        with ExitStack() as locks:
            for p in params:
                locks.enter_context(exclusive_param_lock(p, timeout_s=2))
            fingerprints = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in params}
            write_json(archive/"parameter_hashes.json", fingerprints)
            retire_jobs(job_dirs, archive, allowed_runs=allowed_runs, lane=lane)
            recovery = {"assumption": "operator_assumed_host_down", "verified_dead": False,
                        "from_host": from_host, "old_owner": owner, "reason": reason,
                        "at_epoch": time.time(), "archive": str(archive),
                        "local_nodes": os.environ.get("E72_LOCAL_NODES", ""),
                        "parent_status": (parent_state or {}).get("status"),
                        "preserved_gate_waiters": coexisting_gate_waiters}
            generation = secrets.token_hex(12)
            write_json(record_path, {"schema": 1, "generation": generation, "phase": "pending",
                                    "allowed_host": socket.gethostname().split(".")[0],
                                    "revoked_hosts": sorted(set(previous_authority.get("revoked_hosts", []))|{from_host.split(".")[0]}),
                                    "recovery": recovery})
            if checkpoint:
                target = Path(checkpoint["target"])
                original = target.read_bytes()
                saved = archive/("unscored_"+target.name)
                saved.write_bytes(original)
                saved.chmod(0o600)
                data = Path(checkpoint["source"]).read_bytes()
                if hashlib.sha256(data).hexdigest() != checkpoint["sha256"]:
                    raise RuntimeError("PHC checkpoint changed before restoration")
                staged = target.with_name(target.name+".recover_"+secrets.token_hex(6))
                staged.write_bytes(data)
                staged.chmod(target.stat().st_mode & 0o777)
                os.replace(staged, target)
                recovery["phc_checkpoint"] = dict(checkpoint, unscored_backup=str(saved),
                                                unscored_sha256=hashlib.sha256(original).hexdigest())
                updated = load(record_path)
                updated["recovery"] = recovery
                write_json(record_path, updated)
            recovered = dict(state, status="stopped", finished=False, rc=1, stop_requested=False,
                             hold_requested=False, worker_recovery=recovery)
            for key in ("hold", "gate_waiter", "gate_waiter_owner", "approval", "approval_post"):
                recovered.pop(key, None)
            recovered.pop("worker_execution", None)
            write_json(state_path, recovered)
    return recovery


def inspect_worker(run, lane):
    base = folder(run, lane)
    record = authority(run, lane)
    path = Path((record.get("owner") or {}).get("heartbeat") or base/"worker_heartbeat.json")
    hb = load(path)
    owner = hb.get("owner") or {}
    return {"owner": owner,
            "owner_sha": hashlib.sha256(json.dumps(owner, sort_keys=True).encode()).hexdigest(),
            "heartbeat_status": hb.get("status"),
            "heartbeat_age_seconds": max(0., time.time()-float(hb.get("epoch") or 0)),
            "authority_phase": record.get("phase"), "generation": record.get("generation")}
