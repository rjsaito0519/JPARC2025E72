"""Atomic JSON publication and reentrant process/thread locks for shared state."""
import fcntl
import json
import os
import re
import stat
import tempfile
import threading
from contextlib import contextmanager
from pathlib import Path

_locks = {}
_locks_guard = threading.Lock()
_held = threading.local()

_PROGRESS_RECORDS = {
    "calib_dispatch_state.json", "slack_thread.json",
    "worker_authority.json", "worker_heartbeat.json", "progress.jsonl",
    "d5_translation_K.json", "d5_translation_Pi.json",
    "d5_position_check.json", "d5_converged.txt",
    "decode_execution.json", "canonical_replace.json",
}


def _shared_calib_root():
    from . import config

    logical = Path(config.OUTPUT_DIR) / "calib"
    if not logical.is_symlink():
        return None
    expected = (Path("/group/had/sks/Users") / Path.home().name
                / "JPARC2025E72/myanalysis/results/calib")
    try:
        physical = logical.resolve(strict=True)
        if physical == expected.resolve(strict=True):
            return physical
    except OSError:
        pass
    return None


def _runtime_relative(path, root):
    if root is None:
        return None
    try:
        relative = path.relative_to(root)
    except ValueError:
        return None
    if not relative.parts:
        return None
    if not (re.fullmatch(r"run\d{5,}", relative.parts[0])
            or relative.parts[0] in {"tmux", "hodo_groups", "unidentified_decode", "binary_pins"}):
        return None
    if any(part.startswith(".") for part in relative.parts):
        return None
    return relative


def runtime_record_is_group_readable(relative):
    """Identify ordinary progress and QA records for had_sks members."""
    if relative is None or not re.fullmatch(r"run\d{5,}", relative.parts[0]):
        return False
    return relative.name in _PROGRESS_RECORDS or (
        relative.name.startswith("cleanup-") and relative.suffix == ".json"
    ) or (
        relative.name == "state.json" and "executions" in relative.parts
    ) or (
        relative.parts[1:2] == ("qa_manifests",)
        and (len(relative.parts) == 3 and relative.suffix == ".json"
             or len(relative.parts) == 4 and relative.suffix == ".pdf")
    )


def _ensure_runtime_directory(path, root, *, exist_ok):
    path = Path(path)
    if path.is_symlink():
        raise PermissionError(f"refusing symlink as calibration output directory: {path}")
    if root is None:
        path.mkdir(parents=True, exist_ok=exist_ok)
        return

    resolved = path.resolve(strict=False)
    relative = _runtime_relative(resolved, root)
    if relative is None:
        path.mkdir(parents=True, exist_ok=exist_ok)
        return
    if not exist_ok and resolved.exists():
        raise FileExistsError(resolved)

    gid = root.stat().st_gid
    root_mode = stat.S_IMODE(root.stat().st_mode)
    if root_mode & 0o050 != 0o050:
        raise PermissionError(f"shared calibration root lacks group r-x: {root}")
    current = root
    for part in relative.parts:
        child = current / part
        created = False
        try:
            info = child.lstat()
        except FileNotFoundError:
            parent_info = current.stat()
            parent_mode = stat.S_IMODE(parent_info.st_mode)
            if parent_info.st_gid != gid or parent_mode & 0o050 != 0o050:
                raise PermissionError(f"cannot safely create calibration directory under: {current}")
            if not (parent_mode & stat.S_ISGID or os.getegid() == gid):
                raise PermissionError(f"new directory would not inherit had_sks group: {current}")
            os.mkdir(child, 0o750)
            info = child.lstat()
            new_mode = 0o2750 if info.st_mode & stat.S_ISGID else 0o750
            os.chmod(child, new_mode)
            info = child.lstat()
            created = True
        if not stat.S_ISDIR(info.st_mode) or stat.S_ISLNK(info.st_mode):
            raise NotADirectoryError(child)
        mode = stat.S_IMODE(info.st_mode)
        if info.st_gid != gid or mode & 0o050 != 0o050 or mode & 0o020:
            raise PermissionError(f"calibration directory lacks safe had_sks access: {child}")
        if created and (info.st_uid != os.getuid() or mode & 0o007):
            raise PermissionError(f"new calibration directory has unsafe owner or other access: {child}")
        current = child


def ensure_runtime_directory(path, *, exist_ok=True):
    """Create a calibration directory, with group traversal in the shared tree."""
    _ensure_runtime_directory(Path(path), _shared_calib_root(), exist_ok=exist_ok)


def set_runtime_record_mode(path, fd):
    path = Path(path)
    root = _shared_calib_root()
    relative = _runtime_relative(path.parent.resolve() / path.name, root)
    if not runtime_record_is_group_readable(relative):
        return
    try:
        entry = path.lstat()
    except FileNotFoundError:
        return
    opened = os.fstat(fd)
    if not stat.S_ISREG(entry.st_mode) or not os.path.samestat(entry, opened):
        return
    gid = root.stat().st_gid
    if opened.st_uid != os.getuid() or opened.st_gid != gid:
        raise PermissionError(f"runtime record has unexpected owner or group: {path}")
    os.fchmod(fd, 0o640)
    verified = os.fstat(fd)
    if verified.st_gid != gid or stat.S_IMODE(verified.st_mode) != 0o640:
        raise PermissionError(f"runtime record did not retain group-readable mode: {path}")


#_____________________________________________________________________________
@contextmanager
def locked_path(path):
    """Serialize a state transaction across threads and hosts using a sidecar."""
    path = Path(path)
    key = str(path.resolve())
    with _locks_guard:
        thread_lock = _locks.setdefault(key, threading.RLock())
    with thread_lock:
        held = getattr(_held, "paths", None)
        if held is None:
            held = _held.paths = set()
        if key in held:
            yield
            return
        path.parent.mkdir(parents=True, exist_ok=True)
        with Path(str(path) + ".lock").open("a") as lock_file:
            fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
            held.add(key)
            try:
                yield
            finally:
                held.remove(key)
                fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)


#_____________________________________________________________________________
def write_json(path, payload):
    """Publish complete JSON with rename on the same filesystem."""
    path = Path(path)
    root = _shared_calib_root()
    _ensure_runtime_directory(path.parent, root, exist_ok=True)
    relative = _runtime_relative(path.parent.resolve() / path.name, root)
    staged = None
    is_group_record = runtime_record_is_group_readable(relative)
    staged_stat = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=path.parent,
            prefix=f".{path.name}.", delete=False,
        ) as stream:
            staged = Path(stream.name)
            json.dump(payload, stream, indent=2, sort_keys=True)
            stream.write("\n")
            stream.flush()
            if is_group_record:
                staged_stat = os.fstat(stream.fileno())
                if staged_stat.st_uid != os.getuid() or staged_stat.st_gid != root.stat().st_gid:
                    raise PermissionError(f"staged runtime record has unexpected owner or group: {staged}")
                os.fchmod(stream.fileno(), 0o640)
                staged_stat = os.fstat(stream.fileno())
                if stat.S_IMODE(staged_stat.st_mode) != 0o640:
                    raise PermissionError(f"staged runtime record is not mode 0640: {staged}")
        os.replace(staged, path)
        if is_group_record:
            published = path.lstat()
            if (not stat.S_ISREG(published.st_mode) or not os.path.samestat(published, staged_stat)
                    or published.st_uid != os.getuid() or published.st_gid != root.stat().st_gid
                    or stat.S_IMODE(published.st_mode) != 0o640):
                raise PermissionError(f"published runtime record failed group-access verification: {path}")
    finally:
        if staged is not None and staged.exists():
            staged.unlink()
