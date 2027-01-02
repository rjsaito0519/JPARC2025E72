"""Transactional replacement of a receipt-proven canonical decode ROOT."""
from __future__ import annotations

import json
import os
from pathlib import Path
import re
import stat
import time

from . import calib_root_retention as retention
from . import calib_state_io, config


def _same_root(expected, actual):
    keys = ("state", "device", "inode", "size", "mtime_ns", "uid", "gid", "mode")
    return all(expected.get(key) == actual.get(key) for key in keys)


def _record_paths(run):
    base = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}"
    if base.is_symlink() or not base.is_dir():
        return []
    return sorted(base.glob("**/decode_attempts/*/decode_execution.json"))


def _find_receipt(row, run, lane, current):
    matches = []
    for path in _record_paths(run):
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"decode execution receipt is linked or unreadable: {path}")
        data = json.loads(path.read_text(encoding="utf-8"))
        if data.get("status") != "verified" or data.get("lane") != lane:
            continue
        for old in data.get("roots", []):
            if (old.get("run_key") == row["run_key"] and old.get("particle") == row["particle"]
                    and old.get("stage") == row["stage"] and old.get("path") == row["root"]
                    and old.get("after") == current):
                matches.append({"record": str(path), "execution_id": data.get("execution_id")})
    if len(matches) != 1:
        raise ValueError(f"existing canonical ROOT has {len(matches)} exact same-operation receipts: {row['root']}")
    return matches[0]


def _backup_path(root, run, execution_id):
    safe_id = re.sub(r"[^A-Za-z0-9_-]", "_", str(execution_id or "unfenced"))[:48]
    parent = Path(config.SCRATCH_DIR) / f"run{int(run):05d}"
    if parent.is_symlink() or not parent.is_dir():
        raise PermissionError(f"run scratch directory is missing or linked: {parent}")
    retention._verify_group_access(parent, is_file=False)
    if not os.access(parent, os.W_OK | os.X_OK):
        raise PermissionError(f"run scratch directory is not writable by this owner: {parent}")
    target = parent / f".{Path(root).name}.replace-{safe_id}"
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"replacement backup already exists: {target}")
    if parent.stat().st_dev != Path(root).parent.stat().st_dev:
        raise OSError(f"replacement backup would cross filesystems: {root}")
    return target


def prepare(attempt_dir, runlist, *, run, lane, execution_id):
    """Back up only canonical roots bound to a prior verified same-operation receipt."""
    run = int(run)
    attempt_dir = Path(attempt_dir)
    transaction = attempt_dir / "canonical_replace.json"
    if transaction.exists() or transaction.is_symlink():
        raise FileExistsError(f"replacement transaction already exists: {transaction}")
    plan = retention.calib_output_plan.plan_decode(runlist)
    rows = [row for row in plan["rows"] if row["run"] == run]
    actions = []
    for row in rows:
        root = Path(row["root"])
        current = retention.root_token(root)
        if current["state"] == "missing":
            continue
        if current["state"] != "regular":
            raise ValueError(f"existing canonical ROOT is linked or not regular: {root}")
        if row["root_role"] not in {"canonical-final-root", "scratch-intermediate-root"}:
            raise ValueError(f"replacement is restricted to standard final/intermediate ROOTs: {root}")
        if current["uid"] != os.getuid() or current["gid"] != retention._group_gid():
            raise PermissionError(f"existing canonical ROOT owner/group mismatch: {root}")
        retention._verify_group_access(root, is_file=True)
        receipt = _find_receipt(row, run, lane, current)
        backup = _backup_path(root, run, execution_id)
        actions.append({"path": str(root), "backup": str(backup), "old_token": current,
                        "run_key": row["run_key"], "particle": row["particle"],
                        "stage": row["stage"], "previous_receipt": receipt,
                        "new_token": None, "state": "planned"})
    if not actions:
        return None
    data = {"schema": 1, "status": "prepared", "run": run, "lane": str(lane),
            "execution_id": str(execution_id) if execution_id else None,
            "runlist": plan["effective_runlist"], "runlist_sha256": plan["runlist_sha256"],
            "started_at": time.time(), "actions": actions}
    calib_state_io.write_json(transaction, data)
    try:
        for action in data["actions"]:
            source, backup = Path(action["path"]), Path(action["backup"])
            if retention.root_token(source) != action["old_token"]:
                raise ValueError(f"canonical ROOT changed before backup: {source}")
            if backup.exists() or backup.is_symlink():
                raise FileExistsError(f"replacement backup appeared concurrently: {backup}")
            os.replace(source, backup)
            if not _same_root(action["old_token"], retention.root_token(backup)) or source.exists() or source.is_symlink():
                raise RuntimeError(f"canonical ROOT backup verification failed: {source}")
            action["state"] = "backed_up"
            calib_state_io.write_json(transaction, data)
    except Exception:
        # No myrun has started. Restore any move that completed before the
        # preparation error; leave the pinned journal if restoration also fails.
        try:
            rollback(transaction, owner_stopped=True, lock_held=True)
        except (OSError, TypeError, ValueError, PermissionError):
            pass
        raise
    data["status"] = "backed_up"
    calib_state_io.write_json(transaction, data)
    return transaction


def _read_transaction(path):
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"replacement journal is missing or linked: {path}")
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("schema") != 1 or data.get("status") not in {"prepared", "backed_up", "verified", "restoring", "complete"}:
        raise ValueError(f"unknown replacement journal: {path}")
    return path, data


def rollback(transaction, *, owner_stopped, lock_held):
    """Restore each receipt-bound old ROOT after a known completed failure."""
    if not owner_stopped or not lock_held:
        raise PermissionError("replacement rollback requires stopped owner and lane lock")
    path, data = _read_transaction(transaction)
    if data["status"] == "complete":
        raise ValueError("replacement transaction already completed")
    data["status"] = "restoring"
    calib_state_io.write_json(path, data)
    for action in data["actions"]:
        original, backup = Path(action["path"]), Path(action["backup"])
        if original.is_symlink():
            raise ValueError(f"new canonical path became a symlink; preserve both versions: {original}")
        backup_token = retention.root_token(backup)
        if backup_token.get("state") == "missing":
            if _same_root(action["old_token"], retention.root_token(original)):
                action["state"] = "restored"
                calib_state_io.write_json(path, data)
                continue
            raise ValueError(f"previous ROOT backup is missing or canonical is not restored: {backup}")
        if not _same_root(action["old_token"], backup_token):
            raise ValueError(f"previous ROOT backup changed; preserve it: {backup}")
        if original.exists():
            current = retention.root_token(original)
            if current["state"] != "regular" or current["uid"] != os.getuid():
                raise ValueError(f"unknown canonical output blocks rollback: {original}")
            if action.get("new_token") and current != action["new_token"]:
                raise ValueError(f"canonical output changed after decode: {original}")
            if not action.get("new_token") and current["mtime_ns"] < int(data["started_at"] * 1e9):
                raise ValueError(f"canonical output predates replacement: {original}")
            original.unlink()
        if original.exists() or original.is_symlink():
            raise FileExistsError(f"canonical restore target is occupied: {original}")
        os.replace(backup, original)
        action["state"] = "restored"
        calib_state_io.write_json(path, data)
    data["status"] = "complete"
    data["outcome"] = "restored_previous"
    data["completed_at"] = time.time()
    calib_state_io.write_json(path, data)
    return data


def recover(transaction, *, owner_stopped, lsf_clear, lock_held):
    """Resume a pinned replacement: commit verified new roots or restore the old set."""
    if not owner_stopped or not lsf_clear or not lock_held:
        raise PermissionError("replacement recovery requires stopped owner, clear LSF, and lane lock")
    path, data = _read_transaction(transaction)
    if data["status"] == "complete":
        return data
    if data["status"] == "verified":
        return commit(path, verified_new_roots=True, lock_held=True)
    return rollback(path, owner_stopped=True, lock_held=True)


def commit(transaction, *, verified_new_roots, lock_held):
    """Retire backups only after every new canonical ROOT is independently verified."""
    if not lock_held or not verified_new_roots:
        raise PermissionError("old ROOT cleanup requires a verified new output and lane lock")
    path, data = _read_transaction(transaction)
    if data["status"] == "complete":
        if data.get("outcome") != "new_verified_previous_removed":
            raise ValueError("replacement transaction completed by rollback")
        return data
    if data["status"] == "backed_up":
        for action in data["actions"]:
            original = Path(action["path"])
            current = retention.root_token(original)
            if current.get("state") != "regular" or current["uid"] != os.getuid():
                raise ValueError(f"new canonical ROOT is missing or unknown: {original}")
            if current["mtime_ns"] < int(data["started_at"] * 1e9):
                raise ValueError(f"new canonical ROOT is not fresh: {original}")
            retention._verify_group_access(original, is_file=True)
            backup = Path(action["backup"])
            if not _same_root(action["old_token"], retention.root_token(backup)):
                raise ValueError(f"previous ROOT backup changed; preserve it: {backup}")
            action["new_token"] = current
            action["state"] = "new_verified"
        data["status"] = "verified"
        calib_state_io.write_json(path, data)
    elif data["status"] != "verified":
        raise ValueError("replacement transaction is not backed up or verified")
    for action in data["actions"]:
        original, backup = Path(action["path"]), Path(action["backup"])
        if retention.root_token(original) != action["new_token"]:
            raise ValueError(f"new canonical ROOT changed before old-version retirement: {original}")
        current_backup = retention.root_token(backup)
        if current_backup.get("state") == "missing" and action.get("state") == "old_removal_started":
            action["state"] = "old_removed"
            calib_state_io.write_json(path, data)
            continue
        if not _same_root(action["old_token"], current_backup):
            raise ValueError(f"previous ROOT backup changed; preserve it: {backup}")
        action["state"] = "old_removal_started"
        calib_state_io.write_json(path, data)
        backup.unlink()
        action["state"] = "old_removed"
        calib_state_io.write_json(path, data)
    data["status"] = "complete"
    data["outcome"] = "new_verified_previous_removed"
    data["completed_at"] = time.time()
    calib_state_io.write_json(path, data)
    return data
