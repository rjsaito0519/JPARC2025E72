"""Atomic publication of an approved E72 ROOT candidate."""
from __future__ import annotations

import hashlib
import os
from pathlib import Path
import stat
import tempfile

from common.lib import config
from ..provenance.history import append_event, read_events
from ..workflow.locking import lock_run
from .promotion import PromotionError, check_promotion, evidence_digest


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _root_healthy(path: Path) -> bool:
    try:
        from ROOT import TFile
    except ImportError as exc:
        raise PromotionError("PyROOT is required to verify ROOT health") from exc
    root_file = TFile.Open(str(path), "READ")
    if not root_file:
        return False
    try:
        return not root_file.IsZombie() and root_file.IsOpen()
    finally:
        root_file.Close()


def _atomic_copy(source: Path, target: Path, expected_hash: str) -> None:
    target.parent.mkdir(mode=0o750, parents=True, exist_ok=True)
    fd, temp_name = tempfile.mkstemp(prefix=f".{target.name}.", suffix=".pending", dir=target.parent)
    temp = Path(temp_name)
    try:
        os.fchmod(fd, 0o640)
        with source.open("rb") as src, os.fdopen(fd, "wb") as dst:
            fd = -1
            while True:
                block = src.read(1024 * 1024)
                if not block:
                    break
                dst.write(block)
            dst.flush()
            os.fsync(dst.fileno())
        if _sha256(temp) != expected_hash or not _root_healthy(temp):
            raise PromotionError("temporary formal ROOT failed hash or ROOT health verification")
        os.link(temp, target, follow_symlinks=False)
        temp.unlink()
        dir_fd = os.open(target.parent, os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
        try:
            os.fsync(dir_fd)
        finally:
            os.close(dir_fd)
    finally:
        if fd >= 0:
            os.close(fd)
        try:
            temp.unlink()
        except FileNotFoundError:
            pass


def _atomic_symlink(target: Path, alias: Path) -> None:
    if alias.exists() and not alias.is_symlink():
        raise PromotionError("DATA_DIR alias collides with a regular file")
    if alias.is_symlink():
        old = Path(os.readlink(alias))
        old = old if old.is_absolute() else alias.parent / old
        if old.resolve(strict=False).parent != target.parent.resolve(strict=False) or not old.name.startswith(f"run{target.parent.name[3:]}_"):
            raise PromotionError("existing DATA_DIR alias escapes the formal run directory")
    name = f".{alias.name}.{os.getpid()}.pending"
    temp = alias.parent / name
    try:
        temp.symlink_to(target)
        os.replace(temp, alias)
        dir_fd = os.open(alias.parent, os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
        try:
            os.fsync(dir_fd)
        finally:
            os.close(dir_fd)
    finally:
        try:
            temp.unlink()
        except FileNotFoundError:
            pass


def _alias_for(root: Path, data_dir: Path) -> Path:
    run_tag = root.parent.name
    suffix = root.name[len(run_tag) + 1 : -5]
    component = suffix.split("_", 1)[0]
    if component == "TPC":
        alias_name = f"{run_tag}_TPC.root"
    elif component == "D5G4":
        raise PromotionError("D5G4 has no DATA_DIR alias")
    else:
        alias_name = f"{run_tag}_{component}.root"
    return data_dir / alias_name


def publish(document: object, history_dir: Path) -> dict:
    """Recheck evidence while locked, then atomically publish ROOT and alias."""
    if not isinstance(document, dict):
        raise PromotionError("top-level JSON value must be an object")
    candidate = document.get("candidate")
    if not isinstance(candidate, dict):
        raise PromotionError("candidate is required")
    run = candidate.get("run")
    component = document.get("component")
    dependency = {"beam_tracking": "beamtracking", "bcin": "bcin", "bcout": "bcout", "d5": "d5"}.get(component, "hodo")
    lock_dir = Path(config.SCRATCH_DIR) / ".promotion-locks"
    event_base = {"kind": "promotion", "run": run, "component": component,
                  "candidate_digest": evidence_digest(document)}
    with lock_run(run, dependency, lock_dir=lock_dir):
        append_event(history_dir, {**event_base, "status": "started"})
        try:
            checked = check_promotion(document, for_publish=True)
            digest = _sha256(Path(checked["candidate_root"]))
            if digest != candidate.get("root_sha256"):
                raise PromotionError("candidate ROOT sha256 does not match evidence")
            if not _root_healthy(Path(checked["candidate_root"])):
                raise PromotionError("candidate ROOT is unhealthy")
            decisions = [event.get("decision") for event in read_events(history_dir)
                         if event.get("kind") == "human_approval"
                         and event.get("candidate_digest") == event_base["candidate_digest"]
                         and event.get("decision") in {"approve", "reject"}]
            if not decisions or decisions[-1] != "approve":
                raise PromotionError("no human approval remains valid for this candidate digest")
            root = Path(checked["formal_root_path"])
            alias = Path(document.get("data_link_path", _alias_for(root, Path(config.DATA_DIR))))
            if document.get("component") in {"bcin", "bcout", "d5"}:
                from .publication_transaction import publish_group
                for member in document.get("dc_group", []):
                    source = Path(member.get("root_path", ""))
                    expected = member.get("root_sha256")
                    if not source.is_file() or not isinstance(expected, str) or _sha256(source) != expected or not _root_healthy(source):
                        raise PromotionError("a BcIn/BcOut/D5 candidate failed digest or ROOT health verification")
                result = publish_group(document, history_dir)
                append_event(history_dir, {**event_base, "status": "success", "transaction": result["transaction"],
                                           "current_path": result["current_path"]})
                return result
            if alias.parent != Path(config.DATA_DIR).absolute():
                raise PromotionError("DATA_DIR alias must be directly under configured DATA_DIR")
            if root.exists() or root.is_symlink():
                if root.is_symlink() or not root.is_file() or _sha256(root) != digest:
                    raise PromotionError("refusing to replace an existing formal ROOT file")
                if alias.is_symlink():
                    linked = Path(os.readlink(alias))
                    linked = linked if linked.is_absolute() else alias.parent / linked
                    if linked == root:
                        append_event(history_dir, {**event_base, "status": "success", "root_sha256": digest,
                                                   "formal_root_path": str(root), "data_link_path": str(alias),
                                                   "idempotent": True})
                        return {"published": True, "idempotent": True, "formal_root_path": str(root),
                                "data_link_path": str(alias), "root_sha256": digest}
                raise PromotionError("formal ROOT already contains this candidate but its alias is not current")
            before = root.read_bytes() if root.exists() else None
            old_alias = os.readlink(alias) if alias.is_symlink() else None
            _atomic_copy(Path(checked["candidate_root"]), root, digest)
            try:
                _atomic_symlink(root, alias)
            except BaseException:
                if before is None:
                    root.unlink(missing_ok=True)
                else:
                    restore_fd, restore_name = tempfile.mkstemp(prefix=f".{root.name}.rollback.", dir=root.parent)
                    with os.fdopen(restore_fd, "wb") as stream:
                        stream.write(before)
                        stream.flush()
                        os.fsync(stream.fileno())
                    os.replace(restore_name, root)
                if old_alias is not None:
                    restore = alias.parent / f".{alias.name}.rollback.{os.getpid()}"
                    restore.symlink_to(old_alias)
                    os.replace(restore, alias)
                raise
            append_event(history_dir, {**event_base, "status": "success", "root_sha256": digest,
                                       "formal_root_path": str(root), "data_link_path": str(alias)})
            return {"published": True, "formal_root_path": str(root), "data_link_path": str(alias), "root_sha256": digest}
        except BaseException as exc:
            append_event(history_dir, {**event_base, "status": "failure", "error": type(exc).__name__})
            raise
