"""Append-only JSON event history for E72 provenance."""
from __future__ import annotations

import json
import os
from pathlib import Path
import secrets
import stat
import time


def _open_history_dir(directory: Path, *, create: bool = True) -> tuple[Path, int]:
    requested = Path(directory)
    if not requested.is_absolute():
        raise ValueError("history directory must be absolute")
    parent = requested.parent.resolve(strict=True)
    if not parent.is_dir():
        raise NotADirectoryError(parent)
    target = parent / requested.name
    created = False
    if create:
        try:
            target.mkdir(mode=0o2750)
            created = True
        except FileExistsError:
            pass
    info = target.lstat()
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
        raise OSError("history directory must be a real directory")
    fd = os.open(target, os.O_RDONLY | getattr(os, "O_DIRECTORY", 0) | getattr(os, "O_NOFOLLOW", 0))
    if created:
        os.fchmod(fd, 0o2750)
    return target, fd


def append_event(directory: Path, event: dict) -> Path:
    """Persist one JSON object as an immutable, uniquely named history record."""
    if not isinstance(event, dict):
        raise TypeError("event must be a dict")
    payload = (json.dumps(event, ensure_ascii=False, separators=(",", ":"), allow_nan=False) + "\n").encode("utf-8")
    target, dir_fd = _open_history_dir(Path(directory))
    temp_name = f".pending-{secrets.token_hex(16)}"
    final_name = f"{time.time_ns()}-{secrets.token_hex(16)}.json"
    fd = -1
    try:
        fd = os.open(temp_name, os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0), 0o640, dir_fd=dir_fd)
        with os.fdopen(fd, "wb", closefd=True) as stream:
            fd = -1
            stream.write(payload)
            stream.flush()
            os.fchmod(stream.fileno(), 0o640)
            os.fsync(stream.fileno())
        os.link(temp_name, final_name, src_dir_fd=dir_fd, dst_dir_fd=dir_fd, follow_symlinks=False)
        os.unlink(temp_name, dir_fd=dir_fd)
        os.fsync(dir_fd)
        return target / final_name
    except BaseException:
        if fd >= 0:
            os.close(fd)
        try:
            os.unlink(temp_name, dir_fd=dir_fd)
        except FileNotFoundError:
            pass
        raise
    finally:
        os.close(dir_fd)


def read_events(directory: Path) -> list[dict]:
    """Read complete JSON events in stable filename order."""
    target, dir_fd = _open_history_dir(Path(directory), create=False)
    try:
        events = []
        for name in sorted(os.listdir(dir_fd)):
            if not name.endswith(".json"):
                continue
            fd = os.open(name, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0), dir_fd=dir_fd)
            with os.fdopen(fd, "r", encoding="utf-8") as stream:
                value = json.load(stream)
            if not isinstance(value, dict):
                raise ValueError(f"history record is not an object: {name}")
            events.append(value)
        return events
    finally:
        os.close(dir_fd)
