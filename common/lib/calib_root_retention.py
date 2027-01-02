"""Receipt-bound cleanup for verified intermediate and interrupted decode ROOTs.

Every destructive operation is fail-closed: callers must hold the run/lane
coordination lock and provide positive owner/LSF or final-approval evidence.
"""
from __future__ import annotations

import fcntl
import hashlib
import json
import os
from pathlib import Path
import secrets
import stat
import time

from . import calib_output_plan, calib_state_io, config


def _group_gid():
    import grp
    return grp.getgrnam("had_sks").gr_gid


from contextlib import contextmanager


@contextmanager
def _decode_lane_lock(run, lane):
    """Take the same lane lock as canonical decode before inspecting ROOTs."""
    base = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}" / "lanes" / str(lane)
    if base.is_symlink() or not base.is_dir():
        raise PermissionError(f"decode lane lock directory is missing or linked: {base}")
    base = base.resolve(strict=True)
    if base.is_relative_to(Path("/group/had/sks")):
        _verify_group_access(base, is_file=False)
    lock_path = base / "canonical_decode.lock"
    if lock_path.is_symlink():
        raise PermissionError(f"decode lane lock is linked: {lock_path}")
    flags = os.O_RDWR | os.O_CREAT | os.O_CLOEXEC | getattr(os, "O_NOFOLLOW", 0)
    fd = os.open(lock_path, flags, 0o640)
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode) or info.st_uid != os.getuid() or info.st_gid != _group_gid():
            raise PermissionError(f"decode lane lock ownership/group mismatch: {lock_path}")
        if stat.S_IMODE(info.st_mode) != 0o640:
            raise PermissionError(f"decode lane lock mode mismatch: {lock_path}")
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise PermissionError(f"an active decode holds the lane lock: {lock_path}") from error
        yield
    finally:
        try:
            fcntl.flock(fd, fcntl.LOCK_UN)
        except OSError:
            pass
        os.close(fd)


def _verify_group_access(path, *, is_file):
    """Verify had_sks mode and effective POSIX ACL access through group parents."""
    path = Path(path)
    group_root = Path("/group/had/sks")
    gid = _group_gid()
    info = path.lstat()
    if is_file:
        if not stat.S_ISREG(info.st_mode) or info.st_gid != gid or not stat.S_IMODE(info.st_mode) & 0o040:
            raise PermissionError(f"ROOT is not a had_sks-readable regular file: {path}")
        current = path.parent
    else:
        current = path
    while current != group_root and current.is_relative_to(group_root):
        entry = current.lstat()
        mode = stat.S_IMODE(entry.st_mode)
        if (not stat.S_ISDIR(entry.st_mode) or stat.S_ISLNK(entry.st_mode)
                or entry.st_gid != gid or mode & 0o050 != 0o050):
            raise PermissionError(f"ROOT parent lacks had_sks read/traverse access: {current}")
        try:
            raw = os.getxattr(current, "system.posix_acl_access", follow_symlinks=False)
        except OSError as error:
            if error.errno in (getattr(os, "ENODATA", 61), getattr(os, "ENOTSUP", 95), 61, 95):
                raw = b""
            else:
                raise PermissionError(f"cannot verify effective ACL for {current}: {type(error).__name__}") from error
        if raw:
            if len(raw) < 4 or (len(raw) - 4) % 8:
                raise PermissionError(f"malformed ACL on ROOT parent: {current}")
            version = int.from_bytes(raw[:4], "little")
            if version != 2:
                raise PermissionError(f"unknown ACL format on ROOT parent: {current}")
            entries = [
                (int.from_bytes(raw[i:i+2], "little"), int.from_bytes(raw[i+2:i+4], "little"),
                 int.from_bytes(raw[i+4:i+8], "little"))
                for i in range(4, len(raw), 8)
            ]
            group_entries = [perm for tag, perm, ident in entries if tag == 4 and ident == 0xFFFFFFFF]
            masks = [perm for tag, perm, _ident in entries if tag == 0x10]
            if len(group_entries) != 1:
                raise PermissionError(f"cannot resolve ACL owning-group access: {current}")
            effective = group_entries[0] & (masks[0] if masks else 7)
            if effective & 5 != 5:
                raise PermissionError(f"effective had_sks ACL lacks directory r-x: {current}")
        if current == group_root:
            break
        current = current.parent
    if not path.is_relative_to(group_root):
        raise PermissionError(f"ROOT is outside managed group storage: {path}")
    if is_file:
        # Root file ACL mask, when present, must preserve group read.
        try:
            raw = os.getxattr(path, "system.posix_acl_access", follow_symlinks=False)
        except OSError as error:
            if error.errno in (61, 95):
                raw = b""
            else:
                raise PermissionError(f"cannot verify ROOT ACL: {type(error).__name__}") from error
        if raw:
            entries = [(int.from_bytes(raw[i:i+2], "little"), int.from_bytes(raw[i+2:i+4], "little"),
                        int.from_bytes(raw[i+4:i+8], "little"))
                       for i in range(4, len(raw), 8)]
            groups = [perm for tag, perm, ident in entries if tag == 4 and ident == 0xFFFFFFFF]
            masks = [perm for tag, perm, _ident in entries if tag == 0x10]
            if len(groups) != 1 or (groups[0] & (masks[0] if masks else 7)) & 4 != 4:
                raise PermissionError(f"effective had_sks ACL lacks ROOT read: {path}")


def root_token(path):
    path = Path(path)
    try:
        info = path.lstat()
    except FileNotFoundError:
        return {"state": "missing", "path": str(path)}
    if stat.S_ISLNK(info.st_mode):
        return {"state": "symlink", "path": str(path), "device": info.st_dev,
                "inode": info.st_ino, "uid": info.st_uid, "gid": info.st_gid}
    if not stat.S_ISREG(info.st_mode):
        return {"state": "other", "path": str(path)}
    return {"state": "regular", "path": str(path), "device": info.st_dev,
            "inode": info.st_ino, "size": info.st_size, "mtime_ns": info.st_mtime_ns,
            "uid": info.st_uid, "gid": info.st_gid, "mode": stat.S_IMODE(info.st_mode)}


def _record_path(attempt_dir):
    return Path(attempt_dir) / "decode_execution.json"


def begin(attempt_dir, runlist, *, run, lane, execution_id, host, pid, started_at=None):
    plan = calib_output_plan.plan_decode(runlist)
    path = _record_path(attempt_dir)
    if path.exists() or path.is_symlink():
        raise FileExistsError(f"decode execution record already exists: {path}")
    record = {
        "schema": 1, "status": "started", "run": int(run) if run is not None else None,
        "lane": str(lane), "execution_id": str(execution_id) if execution_id else None,
        "host": str(host), "pid": int(pid), "started_at": float(started_at or time.time()),
        "effective_runlist": plan["effective_runlist"],
        "runlist_sha256": plan["runlist_sha256"],
        "roots": [{"run_key": row["run_key"], "run": row["run"],
                   "particle": row["particle"], "stage": row["stage"],
                   "root_role": row["root_role"], "path": row["root"],
                   "before": root_token(row["root"]), "after": None}
                  for row in plan["rows"]],
        "updated_at": time.time(),
    }
    calib_state_io.write_json(path, record)
    return record


def update(attempt_dir, *, status, myrun_rc=None, stat_path=None, detail=None):
    path = _record_path(attempt_dir)
    if path.is_symlink() or not path.is_file():
        raise FileNotFoundError(f"decode execution record missing or linked: {path}")
    record = json.loads(path.read_text(encoding="utf-8"))
    if record.get("status") not in {"started", "failed", "verified"}:
        raise ValueError("unknown decode execution record state")
    record["status"] = str(status)
    record["myrun_rc"] = myrun_rc
    record["stat_path"] = str(stat_path) if stat_path else None
    record["stat_snapshot"] = None
    if stat_path:
        try:
            record["stat_snapshot"] = json.loads(Path(stat_path).read_text(encoding="utf-8"))
        except (OSError, TypeError, ValueError):
            record["stat_snapshot"] = None
    record["detail"] = str(detail)[:1000] if detail else None
    record["updated_at"] = time.time()
    record["roots"] = [dict(row, after=root_token(row["path"])) for row in record["roots"]]
    calib_state_io.write_json(path, record)
    return record


def _run_root(path, run):
    path = Path(path)
    for root in (Path(config.SCRATCH_DIR), Path(config.DECODE_DIR)):
        expected = root / f"run{int(run):05d}"
        if path.is_relative_to(expected):
            return True
    return False


def _validate_record(record, expected_execution_id):
    if record.get("schema") != 1 or not record.get("run") or not record.get("lane"):
        raise ValueError("incomplete decode execution identity")
    if record.get("execution_id") != expected_execution_id:
        raise ValueError("execution ID changed")
    if not record.get("roots") or not record.get("effective_runlist") or not record.get("runlist_sha256"):
        raise ValueError("decode record lacks runlist or ROOT bindings")
    return int(record["run"])


def plan_interrupted_cleanup(record_path, *, expected_execution_id,
                             lock_held, owner_stopped, lsf_clear):
    """Plan removal only for exact ROOTs from an abandoned, unverified attempt."""
    if not (lock_held and owner_stopped and lsf_clear):
        raise PermissionError("cleanup requires held coordination lock and positive stopped/LSF-clear evidence")
    path = Path(record_path)
    if path.is_symlink() or not path.is_file():
        raise ValueError("decode record is missing or linked")
    raw = path.read_bytes()
    record = json.loads(raw)
    run = _validate_record(record, expected_execution_id)
    if record.get("status") == "verified":
        raise ValueError("verified decode outputs are protected")
    actions = []
    for row in record["roots"]:
        target = Path(row["path"])
        before = row.get("before") or {}
        current = root_token(target)
        if before.get("state") != "missing" or current.get("state") == "missing":
            continue
        if current.get("state") != "regular" or not _run_root(target, run):
            raise ValueError(f"unknown, linked, or out-of-scope ROOT is protected: {target}")
        if current["mtime_ns"] < int(record["started_at"] * 1e9):
            raise ValueError(f"ROOT predates this execution and is protected: {target}")
        if current["uid"] != os.getuid() or current["gid"] != _group_gid():
            raise PermissionError(f"ROOT owner/group is not the expected had_sks writer: {target}")
        _verify_group_access(target, is_file=True)
        prior = row.get("after")
        if prior and prior.get("state") == "regular" and prior != current:
            raise ValueError(f"ROOT identity changed after execution record: {target}")
        actions.append({"path": str(target), "token": current,
                        "run_key": row["run_key"], "stage": row["stage"],
                        "particle": row["particle"]})
    plan = {"schema": 1, "kind": "interrupted-incomplete-roots", "run": run,
            "lane": record["lane"], "execution_id": expected_execution_id,
            "record": str(path), "record_sha256": hashlib.sha256(raw).hexdigest(),
            "actions": actions, "lock_held": True,
            "owner_stopped": True, "lsf_clear": True}
    plan["sha256"] = hashlib.sha256(json.dumps(plan, sort_keys=True).encode()).hexdigest()
    return plan


def apply_interrupted_cleanup(plan, *, expected_sha256, lock_held,
                              owner_stopped, lsf_clear):
    if (not lock_held or not owner_stopped or not lsf_clear
            or plan.get("sha256") != expected_sha256):
        raise PermissionError("cleanup authorization evidence changed")
    record_path = Path(plan["record"])
    raw = record_path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != plan.get("record_sha256"):
        raise ValueError("decode execution record changed after cleanup plan")
    record = json.loads(raw)
    _validate_record(record, plan["execution_id"])
    for action in plan["actions"]:
        path = Path(action["path"])
        if root_token(path) != action["token"]:
            raise ValueError(f"ROOT changed after cleanup plan: {path}")
        _verify_group_access(path, is_file=True)
    run_base = Path(config.OUTPUT_DIR) / "calib" / f"run{int(plan['run']):05d}"
    journal_dir = run_base / "retention_cleanup"
    calib_state_io.ensure_runtime_directory(journal_dir, exist_ok=True)
    journal_path = journal_dir / f"cleanup-{plan['lane']}-{secrets.token_hex(8)}.json"
    journal = {"schema": 1, "run": int(plan["run"]), "lane": plan["lane"],
               "kind": "interrupted-incomplete-roots", "status": "pending",
               "execution_id": plan["execution_id"], "record_sha256": plan["record_sha256"],
               "created_at": time.time(), "actions": plan["actions"], "removed": []}
    calib_state_io.write_json(journal_path, journal)
    return _resume_cleanup_journals(plan["run"], plan["lane"])


def sweep_interrupted_execution(record_path, *, expected_execution_id,
                                owner_stopped, lsf_clear):
    """Lock, revalidate and resume an explicitly proven stopped execution cleanup."""
    path = Path(record_path)
    if path.is_symlink() or not path.is_file():
        return {"removed": [], "blocked": "decode execution record is missing or linked"}
    try:
        record = json.loads(path.read_text(encoding="utf-8"))
        run = _validate_record(record, expected_execution_id)
        with _decode_lane_lock(run, record["lane"]):
            plan = plan_interrupted_cleanup(
                path, expected_execution_id=expected_execution_id, lock_held=True,
                owner_stopped=owner_stopped, lsf_clear=lsf_clear,
            )
            return apply_interrupted_cleanup(
                plan, expected_sha256=plan["sha256"], lock_held=True,
                owner_stopped=owner_stopped, lsf_clear=lsf_clear,
            )
    except (OSError, TypeError, ValueError, PermissionError) as error:
        return {"removed": [], "blocked": f"{type(error).__name__}: {error}"}


def _record_paths(run):
    base = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}"
    if base.is_symlink() or not base.is_dir():
        return []
    return sorted(base.glob("**/decode_attempts/*/decode_execution.json"))


def _resume_cleanup_journals(run, lane):
    base = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}" / "retention_cleanup"
    if base.is_symlink() or not base.is_dir():
        return {"removed": [], "blocked": None}
    removed = []
    for path in sorted(base.glob(f"cleanup-{lane}-*.json")):
        if path.is_symlink() or not path.is_file():
            return {"removed": removed, "blocked": f"cleanup journal is linked or unreadable: {path}"}
        journal = json.loads(path.read_text(encoding="utf-8"))
        if journal.get("status") == "complete":
            continue
        if (journal.get("schema") != 1 or journal.get("run") != int(run)
                or journal.get("lane") != lane or journal.get("status") != "pending"):
            return {"removed": removed, "blocked": f"unknown cleanup journal state: {path}"}
        for action in journal.get("actions", []):
            target = Path(action["path"])
            if not _run_root(target, run):
                return {"removed": removed, "blocked": f"cleanup journal target is outside this run: {target}"}
            current = root_token(target)
            if current.get("state") == "missing":
                if str(target) not in journal["removed"]:
                    journal["removed"].append(str(target))
                    calib_state_io.write_json(path, journal)
                continue
            if current != action["token"]:
                return {"removed": removed, "blocked": f"cleanup target changed: {target}"}
            _verify_group_access(target, is_file=True)
            target.unlink()
            removed.append(str(target))
            journal["removed"].append(str(target))
            calib_state_io.write_json(path, journal)
        journal["status"] = "complete"
        journal["completed_at"] = time.time()
        calib_state_io.write_json(path, journal)
    return {"removed": removed, "blocked": None}


def _terminal_failed_stat(record):
    snapshot = record.get("stat_snapshot")
    if not isinstance(snapshot, dict) or not snapshot:
        return False
    states = []
    def visit(value):
        if isinstance(value, dict):
            for key, item in value.items():
                if str(key).lower() in {"stat", "status"} and isinstance(item, str):
                    states.append(item.upper())
                elif isinstance(item, (dict, list)):
                    visit(item)
        elif isinstance(value, list):
            for item in value:
                visit(item)
    visit(snapshot)
    return bool(states) and all(state in {"EXIT", "BJOB-EXIT", "FAILED", "DONE"} for state in states)


def sweep_failed_incomplete(run, lane, *, lock_held):
    """Automatically sweep only exact self-origin failed ROOTs after terminal stat."""
    if not lock_held:
        return {"removed": [], "blocked": "canonical decode lane lock is not held"}
    if lane not in {"hodo", "bcin", "bcout", "d5"}:
        return {"removed": [], "blocked": "lane is outside retention policy"}
    paths = _record_paths(run)
    records = []
    for path in paths:
        if path.is_symlink() or not path.is_file():
            return {"removed": [], "blocked": f"linked or unreadable execution record: {path}"}
        data = json.loads(path.read_text(encoding="utf-8"))
        if int(data.get("run") or -1) != int(run) or data.get("lane") != lane:
            continue
        if data.get("status") == "started":
            return {"removed": [], "blocked": "an earlier execution is still started or its stop is unproven"}
        if data.get("status") == "failed" and data.get("myrun_rc") is not None:
            if not _terminal_failed_stat(data):
                return {"removed": [], "blocked": "failed execution lacks terminal runmanager stat proof"}
            records.append((path, data))
    actions = []
    for record_path, record in records:
        if record.get("execution_id") is None:
            return {"removed": [], "blocked": f"failed execution lacks execution ID: {record_path}"}
        for row in record.get("roots", []):
            before, after = row.get("before") or {}, row.get("after") or {}
            target = Path(row.get("path", ""))
            if before.get("state") != "missing" or after.get("state") != "regular":
                continue
            current = root_token(target)
            if current.get("state") == "missing":
                continue
            if current != after or not _run_root(target, run):
                return {"removed": [], "blocked": f"failed ROOT identity or path is unknown: {target}"}
            _verify_group_access(target, is_file=True)
            actions.append({"path": str(target), "token": current,
                            "execution_id": record["execution_id"],
                            "record": str(record_path), "run_key": row["run_key"]})
    unique = {action["path"]: action for action in actions}
    if not unique:
        return {"removed": [], "blocked": None}
    run_base = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}"
    journal_dir = run_base / "retention_cleanup"
    calib_state_io.ensure_runtime_directory(journal_dir, exist_ok=True)
    journal_path = journal_dir / f"cleanup-{lane}-{secrets.token_hex(8)}.json"
    journal = {"schema": 1, "run": int(run), "lane": lane, "kind": "failed-incomplete-roots",
               "status": "pending", "created_at": time.time(),
               "actions": list(unique.values()), "removed": []}
    calib_state_io.write_json(journal_path, journal)
    return _resume_cleanup_journals(run, lane)


def cleanup_approved_intermediates(run, lane, *, approval_verified, lock_held):
    """Remove only receipt-bound scratch ROOTs after verified final approval.

    Candidate/study paths are excluded by requiring the exact `scratch-intermediate-root`
    role. Every final ROOT is rechecked against its successful execution receipt first.
    """
    if not approval_verified or not lock_held:
        return {"removed": [], "blocked": "final approval or run lock is not verified"}
    if lane not in {"hodo", "bcin", "bcout", "d5"}:
        return {"removed": [], "blocked": "lane is outside retention policy"}
    try:
        lane_lock = _decode_lane_lock(run, lane)
        lane_lock.__enter__()
    except (OSError, PermissionError) as error:
        return {"removed": [], "blocked": str(error)}
    try:
        return _cleanup_approved_intermediates_locked(run, lane)
    finally:
        lane_lock.__exit__(None, None, None)


def _cleanup_approved_intermediates_locked(run, lane):
    resumed = _resume_cleanup_journals(run, lane)
    if resumed["blocked"]:
        return resumed
    paths = _record_paths(run)
    records = []
    for path in paths:
        if path.is_symlink() or not path.is_file():
            return {"removed": [], "blocked": f"linked or unreadable execution record: {path}"}
        data = json.loads(path.read_text(encoding="utf-8"))
        if int(data.get("run") or -1) != int(run):
            continue
        if data.get("status") == "started":
            return {"removed": [], "blocked": "an execution is still started or its stop is unproven"}
        records.append(data)
    finals = []
    for record in records:
        if record.get("status") != "verified" or record.get("lane") != lane:
            continue
        for row in record.get("roots", []):
            if row.get("root_role") != "canonical-final-root":
                continue
            token = row.get("after") or {}
            if token.get("state") != "regular" or root_token(row["path"]) != token:
                return {"removed": [], "blocked": f"final ROOT no longer matches its receipt: {row['path']}"}
            _verify_group_access(row["path"], is_file=True)
            finals.append((row.get("stage"), row.get("particle")))
    if not finals:
        return {"removed": [], "blocked": "no verified canonical final ROOT receipt for approved lane"}
    candidates = []
    for record in records:
        for row in record.get("roots", []):
            if row.get("root_role") != "scratch-intermediate-root" or row.get("stage") != lane:
                continue
            if (row.get("stage"), row.get("particle")) not in finals:
                continue
            token = row.get("after") or {}
            current = root_token(row["path"])
            if current.get("state") == "missing":
                continue
            if token.get("state") != "regular" or current != token:
                return {"removed": [], "blocked": f"intermediate ROOT changed or is unknown: {row['path']}"}
            _verify_group_access(row["path"], is_file=True)
            if not _run_root(Path(row["path"]), run):
                return {"removed": [], "blocked": f"intermediate ROOT is outside this run: {row['path']}"}
            candidates.append((Path(row["path"]), token))
    unique = {}
    for path, token in candidates:
        unique[str(path)] = token
    for text, token in unique.items():
        if root_token(text) != token:
            return {"removed": [], "blocked": f"intermediate ROOT changed before cleanup: {text}"}
    run_base = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}"
    journal_dir = run_base / "retention_cleanup"
    calib_state_io.ensure_runtime_directory(journal_dir, exist_ok=True)
    journal_path = journal_dir / f"cleanup-{lane}-{secrets.token_hex(8)}.json"
    journal = {"schema": 1, "run": int(run), "lane": lane, "status": "pending",
               "created_at": time.time(), "actions": [
                   {"path": text, "token": token} for text, token in unique.items()],
               "removed": []}
    calib_state_io.write_json(journal_path, journal)
    resumed = _resume_cleanup_journals(run, lane)
    if resumed["blocked"]:
        return resumed
    return {"removed": resumed["removed"], "blocked": None}
