"""Boot-change-only recovery of an interrupted grouped Hodo PHC round.

Only this representative's worker is retired. Parent mirrors and other lanes
remain unchanged. The last scored input comes exclusively from phc_checkpoint.
An incomplete publication is fenced until finish() revalidates the archived
intent, all group members, scheduler, leases and parameter hashes.
"""
from contextlib import ExitStack, contextmanager
import copy
import hashlib
import json
from pathlib import Path
import re
import secrets
import socket
import time

from . import calib_abandoned as ca, calib_recovery, hodo_group, config, param
from .calib_state_io import write_json


def _group(state, run):
    configs = {row.get("opts", {}).get("group_config")
               for row in (state.get("plan") or {}).get("steps", [])
               if row.get("opts", {}).get("group_config")}
    if len(configs) != 1:
        raise ValueError("One saved Hodo group configuration is required")
    path = Path(configs.pop()).resolve()
    group = hodo_group.load_group(path)
    if not group or group["representative_run"] != run:
        raise ValueError("Worker is not the saved group representative")
    return group, path


def _batch(members):
    result = ca.subprocess.run(
        ["bjobs", "-u", "sryuta", "-noheader", "-o", "jobid stat job_name:256"],
        capture_output=True, text=True, timeout=20, check=False)
    if result.returncode:
        raise ValueError("LSF query failed")
    for line in result.stdout.splitlines():
        fields = line.split(None, 2)
        if len(fields) != 3 or not re.fullmatch(r"[0-9]+(?:\[[0-9,-]+\])?", fields[0]):
            raise ValueError("Unknown LSF output")
        references = {int(x) for x in re.findall(r"(?<![A-Za-z0-9])run([0-9]+)(?![0-9])", fields[2])}
        if references.intersection(members) and fields[1] not in ("DONE", "EXIT"):
            raise ValueError("Group member has active or unknown LSF jobs")
    return {"stdout_sha256": ca._sha(result.stdout.encode()), "at": time.time()}


def _boot_dead(owner):
    ca._dead(owner)
    if owner["boot_id"] == Path("/proc/sys/kernel/random/boot_id").read_text().strip():
        raise ValueError("Only a verified same-host boot change permits Hodo recovery")


def _target(state, authority, run):
    if (state.get("status") != "running" or state.get("step") != "hodo_hdphc"
            or state.get("finished") or state.get("hold")
            or any(state.get(k) for k in ("stop_requested", "hold_requested", "approval", "approval_post"))
            or (state.get("plan") or {}).get("local") is not False
            or state.get("approval_mode") == "auto"
            or (state.get("plan") or {}).get("auto") is True):
        raise ValueError("Only unfinished manual batch PHC without a hold/stop is eligible")
    if authority.get("phase") not in ("active", "stopped"):
        raise ValueError("Authority is unresolved; use pinned finish")
    owner = authority.get("owner")
    _boot_dead(owner)
    if state.get("worker") and any(state["worker"].get(k) != owner.get(k) for k in ca.IDENTITY_KEYS):
        raise ValueError("Hodo worker and authority disagree")


@contextmanager
def _guard(run, *, finishing=None):
    ca._cd()  # Import preflight before any publication.
    base, sp, ap = ca._paths(run, "hodo")
    state = ca._read(sp)[1]
    group, group_path = _group(state, run)
    members = sorted(group["runs"])
    root = Path(config.OUTPUT_DIR)/"calib"
    # Lock the exact native sidecars of every existing group member/lane.
    files = {sp, ap}
    for member in members:
        directory = root/f"run{member:05d}"
        parent = directory/"calib_dispatch_state.json"
        if parent.exists():
            files.add(parent)
        for lane in ("hodo", "bcin", "bcout", "d5"):
            folder = directory/"lanes"/lane
            if folder.is_dir():
                files.update((folder/"calib_dispatch_state.json", folder/"worker_authority.json"))
    with ExitStack() as locks:
        for path in sorted(files, key=str):
            locks.enter_context(ca._lock(path))
        records, raw_files = {}, {}
        for path in sorted(files, key=str):
            if path.exists():
                raw, value = ca._read(path)
                raw_files[path] = raw
                records[path] = value
        state, authority = records[sp], records[ap]
        if _group(state, run) != (group, group_path):
            raise ValueError("Group plan changed while locking")
        # Lock every extant fenced lane generation, including completed lanes.
        for path, value in records.items():
            if path.name == "worker_authority.json":
                generation = value.get("generation")
                if not isinstance(generation, str) or not re.fullmatch(r"[A-Za-z0-9_-]+", generation):
                    raise ValueError("Unknown group member authority")
                locks.enter_context(ca._lock(path.parent/f"execution_{generation}.lock", sidecar=False))
        hodo_parameters = {p.resolve() for member in members
                           for p in calib_recovery._parameter_paths(member, "hodo")}
        def idle_lane(path, value):
            if value.get("status") == "approved" and value.get("finished") is True:
                return True
            if (value.get("status") != "stopped" or value.get("finished")
                    or value.get("approval") or value.get("approval_post")):
                return False
            record = records.get(path.parent/"worker_authority.json", {})
            if record.get("phase") != "stopped":
                return False
            ca._dead(record.get("owner"))
            ctx = value.get("worker_execution") or {}
            if any(ctx.get(k) != record.get(k) for k in
                   ("run", "lane", "generation", "execution_id")):
                return False
            member = int(path.parent.parent.parent.name.removeprefix("run"))
            other_parameters = {p.resolve() for p in
                                calib_recovery._parameter_paths(member, path.parent.name)}
            return not hodo_parameters.intersection(other_parameters)
        for path, value in records.items():
            if path == sp or path.name == "worker_authority.json":
                continue
            if path.parent.name.startswith("run"):  # Parent mirror
                if path.parent.name == f"run{run:05d}":
                    if (value.get("mode") != "lane_coordinator" or value.get("finished")
                            or any(value.get(k) for k in ("stop_requested", "hold_requested", "hold", "approval"))):
                        raise ValueError("Representative parent is explicitly stopped/held/completed")
                    for lane in ("bcin", "bcout", "d5"):
                        actual = records.get(path.parent/"lanes"/lane/"calib_dispatch_state.json", {})
                        if actual.get("status") != "approved" or actual.get("finished") is not True:
                            raise ValueError("Other representative lanes are not approved")
                elif (value.get("status") in ("held", "failed")
                      or value.get("stop_requested") or value.get("hold_requested")):
                    raise ValueError("Another group member coordinator is unresolved")
                elif value.get("status") == "running":
                    actuals = [(item_path, item) for item_path, item in records.items()
                               if item_path.name == "calib_dispatch_state.json"
                               and item_path.parent.parent == path.parent/"lanes"]
                    if not actuals or any(not idle_lane(item_path, item)
                                          for item_path, item in actuals):
                        raise ValueError("Another group member coordinator is unresolved")
                for owner in (value.get("worker"), value.get("owner")):
                    if owner:
                        _boot_dead(owner)
            else:
                if not idle_lane(path, value):
                    raise ValueError("Another group lane is active, undecided or not safely stopped")
        if finishing is None:
            snap = ca._snapshot(run, "hodo")
            execution_path = snap[3]
            execution_raw = snap[7][execution_path]
        else:
            ctx = state.get("worker_execution") or {}
            if any(authority.get(k) != ctx.get(k) for k in ("run", "lane", "generation", "execution_id")):
                raise ValueError("Incomplete repair execution changed")
            execution_path = base/"executions"/ctx["execution_id"]/"state.json"
            execution_raw = execution_path.read_bytes()
        checkpoint = calib_recovery.phc_checkpoint(run, "hodo", state, group)
        if not checkpoint:
            raise ValueError("A native last-scored PHC checkpoint is required")
        parameters = sorted({p.resolve() for member in members
                             for p in calib_recovery._parameter_paths(member, "hodo")}, key=str)
        target = Path(checkpoint["target"]).resolve()
        if target not in parameters:
            raise ValueError("Checkpoint target is outside existing group parameters")
        for path in parameters:
            locks.enter_context(param.exclusive_param_lock(path, timeout_s=0.01))
        checkpoint = calib_recovery.phc_checkpoint(run, "hodo", state, group)
        journal = hodo_group.group_dir(group["name"])/"hdphc_rounds"/"journal.jsonl"
        all_bytes = dict(raw_files)
        all_bytes[execution_path] = execution_raw
        all_bytes.update({p: p.read_bytes() for p in parameters})
        source = Path(checkpoint["source"]).resolve()
        all_bytes[source] = source.read_bytes()
        all_bytes[journal] = journal.read_bytes()
        all_bytes[group_path] = group_path.read_bytes()
        pin = {str(path): ca._sha(raw) for path, raw in all_bytes.items()}
        yield {"base": base, "sp": sp, "ap": ap, "state": state, "authority": authority,
               "group": group, "checkpoint": checkpoint, "target": target,
               "bytes": all_bytes, "pin": pin, "parameters": parameters,
               "batch": _batch(members)}


def inspect(run):
    with _guard(run) as data:
        _target(data["state"], data["authority"], run)
        return {"run": run, "pin": data["pin"], "group": data["group"]["name"],
                "members": data["group"]["runs"], "checkpoint": data["checkpoint"],
                "batch": data["batch"], "dry_run": True}


def _publish(run, data, intent, intent_path):
    checkpoint = intent["checkpoint"]
    target = Path(checkpoint["target"]).resolve()
    desired = (intent_path.parent/"checkpoint.bin").read_bytes()
    if ca._sha(desired) != checkpoint["sha256"]:
        raise ValueError("Archived checkpoint hash changed")
    param._atomic_parameter_bytes(target, desired)
    if ca._sha(target.read_bytes()) != checkpoint["sha256"]:
        raise ValueError("Checkpoint restoration readback failed")
    # The generic publisher verifies both native state snapshots, then commits
    # authority last; it never changes a parent or approved sibling.
    return ca._publish(run, "hodo", intent, intent_path, data["ap"])


def repair(run, *, expected_pin, reason):
    if not isinstance(reason, str) or not reason.strip():
        raise ValueError("A reason is required")
    with _guard(run) as data:
        _target(data["state"], data["authority"], run)
        if data["pin"] != expected_pin:
            raise ValueError("Pinned Hodo group/checkpoint/parameters changed")
        state, authority = data["state"], data["authority"]
        repair_id = secrets.token_hex(12)
        archive = data["base"]/"abandoned_history"/repair_id
        archive.mkdir(parents=True, exist_ok=False)
        manifest = {}
        for index, (path, raw) in enumerate(sorted(data["bytes"].items(), key=lambda item: str(item[0]))):
            name = f"input_{index:03d}.bin"
            ca._archive_bytes(archive/name, raw)
            manifest[str(path)] = name
        checkpoint = dict(data["checkpoint"], target=str(data["target"]))
        ca._archive_bytes(archive/"checkpoint.bin", Path(checkpoint["source"]).read_bytes())
        target_state = copy.deepcopy(state)
        for key in ("worker", "gate_waiter", "gate_waiter_owner", "gate_waiter_pid"):
            target_state.pop(key, None)
        target_state.update(status="stopped", rc=1, finished=False,
                            updated_at=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
        target_state["abandoned_repair"] = {"repair_id": repair_id, "reason": reason,
                                           "previous_status": "running", "phc_checkpoint": checkpoint}
        target_authority = dict(authority, phase="stopped", abandoned_repair_id=repair_id)
        intent = {"schema": 1, "phase": "prepared", "kind": "boot_changed_hodo_phc",
                  "run": run, "lane": "hodo", "repair_id": repair_id, "reason": reason,
                  "pin": data["pin"], "manifest": manifest, "checkpoint": checkpoint,
                  "group": data["group"], "target_state": target_state,
                  "target_authority": target_authority, "original_authority": authority}
        intent_path = archive/"intent.json"
        write_json(intent_path, intent)
        write_json(data["ap"], dict(authority, phase="pending", allowed_host=ca.BLOCKED_HOST,
                                   abandoned_repair_id=repair_id, abandoned_intent=str(intent_path)))
        try:
            return _publish(run, data, intent, intent_path)
        except Exception as error:
            raise RuntimeError("Hodo repair incomplete; resume fenced; use pinned finish") from error


def finish(run, *, intent_path, expected_intent_sha):
    intent_path = Path(intent_path).resolve()
    base = ca._paths(run, "hodo")[0].resolve()
    if intent_path.name != "intent.json" or not intent_path.is_relative_to(base/"abandoned_history"):
        raise ValueError("Intent is outside the native archive")
    raw, intent = ca._read(intent_path)
    if (ca._sha(raw) != expected_intent_sha or intent.get("kind") != "boot_changed_hodo_phc"
            or intent.get("run") != run):
        raise ValueError("Pinned Hodo intent changed")
    with _guard(run, finishing=intent) as data:
        authority = data["authority"]
        original = intent["original_authority"]
        _boot_dead(original["owner"])
        if (authority.get("phase") != "pending" or authority.get("allowed_host") != ca.BLOCKED_HOST
                or authority.get("abandoned_repair_id") != intent["repair_id"]
                or any(authority.get(k) != original.get(k) for k in
                       ("run", "lane", "generation", "execution_id", "owner"))):
            raise ValueError("Hodo repair fence changed")
        for path, sha in intent["pin"].items():
            if ca._sha((intent_path.parent/intent["manifest"][path]).read_bytes()) != sha:
                raise ValueError("Archived Hodo input changed")
            if path == str(data["ap"]):
                continue
            current = Path(path).read_bytes()
            allowed = ca._sha(current) == sha
            if Path(path) == data["target"]:
                allowed = allowed or ca._sha(current) == intent["checkpoint"]["sha256"]
            elif Path(path) in (data["sp"], data["base"]/"executions"/original["execution_id"]/"state.json"):
                allowed = allowed or json.loads(current) == intent["target_state"]
            if not allowed:
                raise ValueError("Group state/parameter changed outside incomplete repair")
        return _publish(run, data, intent, intent_path)
