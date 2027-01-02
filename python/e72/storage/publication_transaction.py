"""Crash-recoverable atomic publication of a same-run DC triplet."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import tempfile

from common.lib import config
from .promotion import PromotionError

_COMPONENTS = ("bcin", "bcout", "d5")


def _digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def _fsync_dir(path: Path) -> None:
    fd = os.open(path, os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _atomic_json(path: Path, value: dict) -> None:
    path.parent.mkdir(mode=0o750, parents=True, exist_ok=True)
    fd, raw = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".pending", dir=path.parent)
    temp = Path(raw)
    try:
        os.fchmod(fd, 0o640)
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            fd = -1
            json.dump(value, stream, sort_keys=True, separators=(",", ":"), allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temp, path)
        _fsync_dir(path.parent)
    finally:
        if fd >= 0:
            os.close(fd)
        temp.unlink(missing_ok=True)


def _atomic_link(target: Path, current: Path) -> None:
    current.parent.mkdir(mode=0o750, parents=True, exist_ok=True)
    temp = current.parent / f".{current.name}.{os.urandom(16).hex()}.pending"
    temp.symlink_to(target)
    try:
        os.replace(temp, current)
    except BaseException:
        temp.unlink(missing_ok=True)
        raise
    _fsync_dir(current.parent)


def _safe_current(current: Path) -> Path | None:
    if not current.is_symlink():
        if current.exists():
            raise PromotionError("current publication path is an existing regular file")
        return None
    target = Path(os.readlink(current))
    target = target if target.is_absolute() else current.parent / target
    run_name = current.name.split("_", 1)[0]
    allowed = Path(config.DECODE_DIR).absolute() / run_name / ".e72-publications"
    if target.parent != allowed and (target.parent.parent != allowed or target.parent.name != ".e72-publications"):
        raise PromotionError("current publication link escapes the configured immutable generations")
    if not target.is_dir() or target.is_symlink():
        raise PromotionError("current publication link is unsafe or incomplete")
    return target


def _validate_group(document: object) -> tuple[int, str, dict[str, dict]]:
    if not isinstance(document, dict) or document.get("component") not in _COMPONENTS:
        raise PromotionError("group publication requires a BcIn/BcOut/D5 component")
    identity = document.get("candidate")
    if not isinstance(identity, dict):
        raise PromotionError("candidate identity is required")
    run, particle, generation = identity.get("run"), identity.get("particle"), identity.get("generation")
    members = document.get("dc_group")
    if not isinstance(members, list) or len(members) != 3:
        raise PromotionError("exactly three DC group members are required")
    by_component = {item.get("component"): item for item in members if isinstance(item, dict)}
    if set(by_component) != set(_COMPONENTS):
        raise PromotionError("DC group must contain exactly BcIn, BcOut and D5")
    selected = by_component[document["component"]]
    for field in ("root_path", "root_sha256", "artifacts"):
        if field in identity and identity[field] != selected.get(field):
            raise PromotionError(f"candidate {field} differs from selected DC group member")
    seen_files = set()
    for component, item in by_component.items():
        if (item.get("run"), item.get("particle"), item.get("generation")) != (run, particle, generation):
            raise PromotionError("DC group members must have the same run, particle and generation")
        if not isinstance(item.get("qa"), dict) or item["qa"].get("passed") is not True:
            raise PromotionError(f"{component} QA must pass")
        path = item.get("root_path")
        expected = item.get("root_sha256")
        if not isinstance(path, str) or not isinstance(expected, str) or len(expected) != 64:
            raise PromotionError(f"{component} ROOT path and SHA-256 are required")
        source = Path(path)
        scratch = Path(config.SCRATCH_DIR).absolute() / f"run{run:05d}" / generation
        if not source.is_absolute() or source.parent != scratch or source.is_symlink() or not source.is_file():
            raise PromotionError(f"{component} candidate is outside its immutable generation")
        info = source.stat()
        file_id = (info.st_dev, info.st_ino)
        if file_id in seen_files:
            raise PromotionError("DC group members must use distinct ROOT files")
        seen_files.add(file_id)
        if _digest(source) != expected:
            raise PromotionError(f"{component} candidate digest mismatch")
        artifacts = item.get("artifacts")
        if not isinstance(artifacts, dict) or set(artifacts) != {"conf", "yaml"}:
            raise PromotionError(f"{component} requires exact conf and YAML artifact bindings")
        for kind in ("conf", "yaml"):
            binding = artifacts[kind]
            if not isinstance(binding, dict) or not isinstance(binding.get("path"), str) or not isinstance(binding.get("sha256"), str):
                raise PromotionError(f"{component} {kind} artifact binding is incomplete")
            artifact = Path(binding["path"])
            if not artifact.is_absolute() or artifact.is_symlink() or not artifact.is_file() or _digest(artifact) != binding["sha256"]:
                raise PromotionError(f"{component} {kind} artifact digest mismatch")
    payload = json.dumps(document, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode()
    return run, hashlib.sha256(payload).hexdigest(), by_component


def _recover_group_journal(journal: Path, transaction: str, run: int, generation: Path) -> None:
    """Finish a switched transaction without losing its original rollback target."""
    if journal.is_symlink():
        raise PromotionError("refusing symlinked group journal")
    try:
        prior = json.loads(journal.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise PromotionError("cannot recover group publication without a valid journal") from exc
    if (not isinstance(prior, dict) or prior.get("transaction") != transaction
            or prior.get("run") != run or prior.get("generation") != str(generation)
            or prior.get("phase") not in ("prepared", "committed") or "previous" not in prior):
        raise PromotionError("group journal does not match the active publication")
    previous = prior["previous"]
    if previous is not None and (
            not isinstance(previous, str) or Path(previous).parent != generation.parent
            or Path(previous).name == ".." or Path(previous) == generation):
        raise PromotionError("invalid previous generation in group journal")
    if prior["phase"] == "prepared":
        _atomic_json(journal, {**prior, "phase": "committed"})


def beam_current_path(run: int, particle: str) -> Path:
    """Never fall back to the legacy particle-independent DC pointer."""
    if particle in ("K", "K-", "k", "k-", "kaon"):
        suffix = "K"
    elif particle in ("Pi", "Pi-", "pi", "pi-", "pion"):
        suffix = "Pi"
    else:
        raise PromotionError("Beam publication requires a K or Pi particle")
    return Path(config.DATA_DIR).absolute() / f"run{run:05d}_DC_{suffix}.current"


def publish_group(document: object, history_dir: Path, *, failpoint=None) -> dict:
    """Stage an immutable triplet then switch one particle-specific current symlink."""
    from copy import deepcopy
    from ..workflow.locking import lock_run

    document = deepcopy(document)
    candidate = document.get("candidate") if isinstance(document, dict) else None
    run = candidate.get("run") if isinstance(candidate, dict) else None
    if type(run) is not int or run <= 0 or document.get("component") not in _COMPONENTS:
        raise PromotionError("invalid Beam publication lock identity")
    lock_dir = Path(config.SCRATCH_DIR) / ".promotion-locks"
    with lock_run(run, document["component"], lock_dir=lock_dir):
        return _publish_group_locked(document, history_dir, failpoint=failpoint)


def _publish_group_locked(document: dict, history_dir: Path, *, failpoint=None) -> dict:
    run, transaction, members = _validate_group(document)
    current = beam_current_path(run, document["candidate"]["particle"])
    if "current_path" in document and document["current_path"] != str(current):
        raise PromotionError("current_path must match the configured run and particle")
    base = Path(config.DECODE_DIR).absolute() / f"run{run:05d}"
    base.mkdir(mode=0o750, parents=True, exist_ok=True)
    generation = base / ".e72-publications" / transaction
    journal = Path(history_dir).absolute() / "transactions" / f"{transaction}.json"
    old_target = _safe_current(current)
    already_current = old_target == generation
    generation.parent.mkdir(mode=0o750, parents=True, exist_ok=True)
    stage = None
    switched = False
    try:
        if generation.exists():
            if generation.is_symlink() or not generation.is_dir():
                raise PromotionError("immutable generation path is occupied unsafely")
            manifest_path = generation / "manifest.json"
            try:
                manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            except (OSError, UnicodeError, json.JSONDecodeError) as exc:
                raise PromotionError("existing immutable generation has no valid manifest") from exc
            expected_members = {c: members[c]["root_sha256"] for c in _COMPONENTS}
            if manifest != {"transaction": transaction, "run": run, "members": expected_members}:
                raise PromotionError("existing immutable generation does not match this transaction")
            for component in _COMPONENTS:
                for name, expected in [(f"{component}.root", members[component]["root_sha256"]),
                                       (f"{component}.conf", members[component]["artifacts"]["conf"]["sha256"]),
                                       (f"{component}.yaml", members[component]["artifacts"]["yaml"]["sha256"])]:
                    artifact = generation / name
                    if artifact.is_symlink() or not artifact.is_file() or _digest(artifact) != expected:
                        raise PromotionError(f"immutable generation artifact failed verification: {name}")
        else:
            pending = generation.parent / f".{transaction}.{os.urandom(16).hex()}.pending"
            pending.mkdir(mode=0o750)
            # Cleanup owns this directory only after exclusive creation succeeds.
            stage = pending
            for component in _COMPONENTS:
                item = members[component]
                for name, source, expected in [
                    (f"{component}.root", Path(item["root_path"]), item["root_sha256"]),
                    (f"{component}.conf", Path(item["artifacts"]["conf"]["path"]), item["artifacts"]["conf"]["sha256"]),
                    (f"{component}.yaml", Path(item["artifacts"]["yaml"]["path"]), item["artifacts"]["yaml"]["sha256"]),
                ]:
                    dest = stage / name
                    with source.open("rb") as src, dest.open("xb") as dst:
                        os.fchmod(dst.fileno(), 0o640)
                        shutil.copyfileobj(src, dst, 1024 * 1024)
                        dst.flush()
                        os.fsync(dst.fileno())
                    if _digest(dest) != expected:
                        raise PromotionError(f"staged artifact digest mismatch: {name}")
                if failpoint:
                    failpoint(f"staged_{component}")
            _atomic_json(stage / "manifest.json", {"transaction": transaction, "run": run, "members": {c: members[c]["root_sha256"] for c in _COMPONENTS}})
            os.replace(stage, generation)
            stage = None
            _fsync_dir(generation.parent)
        if already_current:
            if "slack_subjects" in document:
                from .promotion import verify_slack_beam
                verify_slack_beam(document, check_content=False)
            _recover_group_journal(journal, transaction, run, generation)
            return {"published": True, "recovered": True, "current_path": str(current), "generation": str(generation), "transaction": transaction}
        _atomic_json(journal, {"transaction": transaction, "run": run, "phase": "prepared", "generation": str(generation), "previous": str(old_target) if old_target else None})
        if failpoint:
            failpoint("prepared")
        if "slack_subjects" in document:
            from .promotion import verify_slack_beam
            verify_slack_beam(document, check_content=False)
        # Mark the switch as pending before the operation: _atomic_link can
        # replace the symlink successfully and then fail while syncing its parent.
        switched = True
        _atomic_link(generation, current)
        if failpoint:
            failpoint("switched")
        _atomic_json(journal, {"transaction": transaction, "run": run, "phase": "committed", "generation": str(generation), "previous": str(old_target) if old_target else None})
        if failpoint:
            failpoint("committed")
        return {"published": True, "recovered": False, "current_path": str(current), "generation": str(generation), "transaction": transaction}
    except BaseException:
        if switched:
            if old_target is None:
                current.unlink(missing_ok=True)
                _fsync_dir(current.parent)
            else:
                _atomic_link(old_target, current)
            _atomic_json(journal, {"transaction": transaction, "run": run, "phase": "rolled_back",
                                   "generation": str(generation), "previous": str(old_target) if old_target else None})
        raise
    finally:
        if stage is not None:
            shutil.rmtree(stage, ignore_errors=True)


def publish_single(document: dict, history_dir: Path, *, failpoint=None) -> dict:
    """Journal and atomically publish one ROOT file and its DATA_DIR alias."""
    from copy import deepcopy
    from ..workflow.locking import lock_run

    document = deepcopy(document)
    candidate = document.get("candidate") if isinstance(document, dict) else None
    run = candidate.get("run") if isinstance(candidate, dict) else None
    if type(run) is not int or run <= 0:
        raise PromotionError("invalid single publication run")
    component = document.get("component")
    if (component not in ("hodo", "beam_tracking", "tpc", "dst") or "dc_group" in document
            or candidate.get("component", component) != component):
        raise PromotionError("invalid single publication component")
    dependency = "beamtracking" if component == "beam_tracking" else "hodo"
    lock_dir = Path(config.SCRATCH_DIR) / ".promotion-locks"
    with lock_run(run, dependency, lock_dir=lock_dir):
        return _publish_single_locked(document, history_dir, failpoint=failpoint)


def _publish_single_locked(document: dict, history_dir: Path, *, failpoint=None) -> dict:
    candidate = document.get("candidate") if isinstance(document, dict) else None
    if not isinstance(candidate, dict):
        raise PromotionError("candidate identity is required")
    artifacts = candidate.get("artifacts")
    if not isinstance(artifacts, dict) or set(artifacts) != {"conf", "yaml"}:
        raise PromotionError("single publication requires conf and YAML artifact bindings")
    run = candidate.get("run")
    source = Path(candidate.get("root_path", ""))
    expected = candidate.get("root_sha256")
    root = Path(document.get("formal_root_path", ""))
    alias = Path(document.get("data_link_path", ""))
    if (not isinstance(run, int) or not source.is_absolute() or source.is_symlink()
            or not source.is_file() or not isinstance(expected, str) or _digest(source) != expected):
        raise PromotionError("single candidate ROOT path or digest is invalid")
    if root.parent != Path(config.DECODE_DIR).absolute() / f"run{run:05d}" or not root.is_absolute():
        raise PromotionError("formal ROOT destination is outside configured run directory")
    if alias.parent != Path(config.DATA_DIR).absolute() or not alias.is_absolute():
        raise PromotionError("DATA_DIR alias must be directly under configured DATA_DIR")
    if alias.exists() and not alias.is_symlink():
        raise PromotionError("DATA_DIR alias collides with a regular file")
    if alias.is_symlink():
        previous = Path(os.readlink(alias))
        previous = previous if previous.is_absolute() else alias.parent / previous
        if previous.is_symlink() or not previous.is_file():
            raise PromotionError("existing DATA_DIR alias is broken or indirect")
        if document.get("component") == "dst" and previous.name != root.name:
            raise PromotionError("existing DATA_DIR alias targets a different DST")
        if (previous.resolve(strict=False).parent != root.parent.resolve(strict=False)
                or not previous.name.startswith(f"run{run:05d}_")):
            raise PromotionError("existing DATA_DIR alias escapes the formal run directory")
    transaction = hashlib.sha256(json.dumps(document, sort_keys=True, separators=(",", ":"),
                                             ensure_ascii=False, allow_nan=False).encode()).hexdigest()
    journal = Path(history_dir).absolute() / "transactions" / f"{transaction}.json"
    root.parent.mkdir(mode=0o750, parents=True, exist_ok=True)
    alias.parent.mkdir(mode=0o750, parents=True, exist_ok=True)
    if root.exists() or root.is_symlink():
        if root.is_symlink() or not root.is_file() or _digest(root) != expected:
            raise PromotionError("refusing to replace an existing formal ROOT file")
        if journal.is_symlink() or not journal.is_file():
            raise PromotionError("missing or unsafe single publication journal")
        try:
            prior = json.loads(journal.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, json.JSONDecodeError) as exc:
            raise PromotionError("invalid single publication journal") from exc
        identity = {"transaction": transaction, "run": run, "root": str(root), "alias": str(alias)}
        if (not isinstance(prior, dict) or any(prior.get(k) != v for k, v in identity.items())
                or prior.get("phase") not in ("prepared", "committed")):
            raise PromotionError("single publication journal mismatch")
        current = os.readlink(alias) if alias.is_symlink() else None
        linked = alias.parent / current if current is not None else None
        result = {"published": True, "formal_root_path": str(root),
                  "data_link_path": str(alias), "root_sha256": expected}
        if linked == root:
            if prior["phase"] == "prepared":
                _fsync_dir(alias.parent)
                _atomic_json(journal, {**prior, "phase": "committed"})
            return {**result, "idempotent": True}
        if (prior["phase"] != "prepared" or "previous_alias" not in prior
                or current != prior["previous_alias"] or (current is None and alias.exists())):
            raise PromotionError("formal ROOT alias changed since preparation")
        _atomic_link(root, alias)
        _atomic_json(journal, {**prior, "phase": "committed"})
        return {**result, "recovered": True}
    stage = root.parent / f".{root.name}.{os.urandom(16).hex()}.pending"
    owned = None
    created_root = False
    switching = False
    old_alias = os.readlink(alias) if alias.is_symlink() else None
    try:
        with source.open("rb") as src, stage.open("xb") as dst:
            owned = os.fstat(dst.fileno())
            os.fchmod(dst.fileno(), 0o640)
            shutil.copyfileobj(src, dst, 1024 * 1024)
            dst.flush(); os.fsync(dst.fileno())
        if _digest(stage) != expected:
            raise PromotionError("staged formal ROOT digest mismatch")
        _atomic_json(journal, {"transaction": transaction, "run": run, "phase": "prepared", "root": str(root), "alias": str(alias), "previous_alias": old_alias})
        os.link(stage, root, follow_symlinks=False)
        created_root = True
        stage.unlink()
        _fsync_dir(root.parent)
        if failpoint: failpoint("prepared")
        switching = True
        _atomic_link(root, alias)
        if failpoint: failpoint("switched")
        _atomic_json(journal, {"transaction": transaction, "run": run, "phase": "committed", "root": str(root), "alias": str(alias), "previous_alias": old_alias})
        return {"published": True, "formal_root_path": str(root), "data_link_path": str(alias), "root_sha256": expected}
    except BaseException:
        # Restore the link before removing its target, even on directory fsync failure.
        if switching and alias.is_symlink() and alias.readlink() == root:
            if old_alias is None:
                alias.unlink()
                _fsync_dir(alias.parent)
            else:
                _atomic_link(Path(old_alias), alias)
        if created_root and root.exists() and os.path.samestat(owned, root.lstat()):
            root.unlink()
            _fsync_dir(root.parent)
        raise
    finally:
        if owned is not None and stage.exists() and os.path.samestat(owned, stage.lstat()):
            stage.unlink()
