"""Fail-closed history writes for the interactive TDC window tools."""
from __future__ import annotations

import datetime
import grp
import hashlib
import os
import stat
import subprocess
from pathlib import Path

from common.lib.param import _atomic_parameter_bytes

GROUP_ROOT = Path("/group/had/sks").resolve()
GROUP_GID = grp.getgrnam("had_sks").gr_gid
HISTORY_BASE = Path(
    "/group/had/sks/Users/sryuta/JPARC2025E72/myanalysis/results/calib/"
    "tdc_window_web/userparam_history"
)


def _acl_entries(path: Path) -> dict[str, str]:
    result = subprocess.run(
        ["getfacl", "-cp", "-n", "--", str(path)],
        check=False, capture_output=True, text=True,
    )
    if result.returncode:
        raise PermissionError(f"cannot inspect ACL: {path}")
    entries: dict[str, str] = {}
    for line in result.stdout.splitlines():
        if line.startswith(("user::", "group::", "mask::", "other::")):
            fields = line.split(":", 2)
            if len(fields) == 3 and fields[1] == "":
                entries[fields[0]] = fields[2]
    return entries


def _check_parent_chain(path: Path, group_root: Path, group_gid: int) -> None:
    resolved = path.resolve(strict=True)
    try:
        relative = resolved.relative_to(group_root)
    except ValueError as error:
        raise PermissionError(f"TDC history path is outside {group_root}: {path}") from error
    directories = [group_root]
    current = group_root
    for part in relative.parts:
        current = current / part
        directories.append(current)
    for directory in directories:
        info = directory.stat()
        acl = _acl_entries(directory)
        group = acl.get("group", "")
        mask = acl.get("mask", group)
        if not directory.is_dir() or info.st_gid != group_gid:
            raise PermissionError(f"TDC history parent owner/group mismatch: {directory}")
        if not all(flag in group and flag in mask for flag in "rx"):
            raise PermissionError(f"had_sks lacks effective r-x on TDC history parent: {directory}")


def _check_managed_directory(path: Path, group_root: Path, group_gid: int) -> None:
    if path.is_symlink() or not path.is_dir():
        raise PermissionError(f"TDC history directory is not a real directory: {path}")
    info = path.stat()
    acl = _acl_entries(path)
    group = acl.get("group", "")
    mask = acl.get("mask", group)
    if info.st_uid != os.getuid() or info.st_gid != group_gid:
        raise PermissionError(f"TDC history directory owner/group mismatch: {path}")
    if stat.S_IMODE(info.st_mode) != 0o2750:
        raise PermissionError(f"TDC history directory must use mode 2750: {path}")
    if not all(flag in group and flag in mask for flag in "rx") or acl.get("other") != "---":
        raise PermissionError(f"TDC history directory ACL is not had_sks r-x / other closed: {path}")
    _check_parent_chain(path, group_root, group_gid)


def _check_managed_file(path: Path, group_gid: int) -> None:
    if path.is_symlink() or not path.is_file():
        raise PermissionError(f"TDC history output is not a regular file: {path}")
    info = path.stat()
    acl = _acl_entries(path)
    group = acl.get("group", "")
    mask = acl.get("mask", group)
    if info.st_uid != os.getuid() or info.st_gid != group_gid:
        raise PermissionError(f"TDC history file owner/group mismatch: {path}")
    if stat.S_IMODE(info.st_mode) != 0o640:
        raise PermissionError(f"TDC history file must use mode 0640: {path}")
    if "r" not in group or "r" not in mask or acl.get("other") != "---":
        raise PermissionError(f"TDC history file ACL is not had_sks read / other closed: {path}")


def _new_managed_directory(parent: Path, path: Path, group_root: Path, group_gid: int) -> None:
    parent_info = parent.stat()
    if not (parent_info.st_mode & stat.S_ISGID or os.getegid() == group_gid):
        raise PermissionError(f"cannot guarantee had_sks ownership for new history directory under {parent}")
    path.mkdir(mode=0o2750)
    info = path.stat()
    if info.st_gid != group_gid:
        raise PermissionError(f"new TDC history directory did not inherit had_sks: {path}")
    if stat.S_IMODE(info.st_mode) != 0o2750:
        path.chmod(0o2750)
    _check_managed_directory(path, group_root, group_gid)


def _write_new_history_file(path: Path, content: bytes, group_gid: int) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o640)
    try:
        os.fchmod(fd, 0o640)
        with os.fdopen(fd, "wb", closefd=False) as stream:
            stream.write(content)
            stream.flush()
            os.fsync(stream.fileno())
    finally:
        os.close(fd)
    _check_managed_file(path, group_gid)
    if path.read_bytes() != content:
        raise OSError(f"TDC history copy verification failed: {path}")


def backup_userparam(
    source: Path,
    *,
    history_base: Path = HISTORY_BASE,
    group_root: Path = GROUP_ROOT,
    group_gid: int = GROUP_GID,
    now: datetime.datetime | None = None,
) -> Path:
    """Save one existing UserParam without overwrite, then verify its group access and bytes."""
    source = Path(source)
    if source.is_symlink() or not source.is_file():
        raise PermissionError(f"TDC UserParam is not a regular file: {source}")
    history_base = Path(history_base)
    group_root = Path(group_root).resolve()
    _check_parent_chain(history_base, group_root, group_gid)
    _check_managed_directory(history_base, group_root, group_gid)

    now = now or datetime.datetime.now()
    day = history_base / now.strftime("%Y%m%d")
    if day.exists():
        _check_managed_directory(day, group_root, group_gid)
    else:
        _new_managed_directory(history_base, day, group_root, group_gid)
    session = day / f"{now:%H%M%S}_{now.microsecond:06d}"
    _new_managed_directory(day, session, group_root, group_gid)

    content = source.read_bytes()
    destination = session / source.name
    _write_new_history_file(destination, content, group_gid)
    if hashlib.sha256(destination.read_bytes()).digest() != hashlib.sha256(content).digest():
        raise OSError(f"TDC history SHA-256 verification failed: {destination}")
    return destination


def publish_userparam(
    target: Path,
    text: str,
    *,
    history_base: Path = HISTORY_BASE,
    group_root: Path = GROUP_ROOT,
    group_gid: int = GROUP_GID,
    now: datetime.datetime | None = None,
) -> Path:
    """Back up an existing TDC UserParam before atomically publishing its updated text."""
    target = Path(target)
    if target.is_symlink() or not target.is_file():
        raise PermissionError(f"TDC UserParam is not a regular existing file: {target}")
    history = backup_userparam(
        target, history_base=history_base, group_root=group_root,
        group_gid=group_gid, now=now,
    )
    _atomic_parameter_bytes(target, text.encode("utf-8"))
    return history
