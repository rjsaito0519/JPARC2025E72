"""Safely materialize canonical ROOT links as same-filesystem hardlinks.

The command is read-only by default. Its apply mode revalidates a complete,
previously reviewed manifest and retains every attempt-side ROOT.
"""
from __future__ import annotations

import argparse
import fcntl
import grp
import hashlib
import json
import os
import stat
import uuid
from contextlib import contextmanager
from pathlib import Path


def _mode(st):
    return stat.S_IMODE(st.st_mode)


def _record(path: Path):
    st = path.stat()
    return {
        "dev": st.st_dev,
        "ino": st.st_ino,
        "size": st.st_size,
        "mtime_ns": st.st_mtime_ns,
        "ctime_ns": st.st_ctime_ns,
        "nlink": st.st_nlink,
        "uid": st.st_uid,
        "gid": st.st_gid,
        "mode": _mode(st),
    }


def _check_directory_chain(path: Path, root: Path, gid: int):
    path = path.resolve(strict=True)
    root = root.resolve(strict=True)
    if not path.is_relative_to(root):
        raise ValueError(f"path escapes expected root: {path}")
    current = path
    while current != root:
        st = current.stat()
        if st.st_gid != gid or _mode(st) & 0o050 != 0o050:
            raise PermissionError(f"directory lacks had_sks group r-x: {current}")
        current = current.parent
    st = root.stat()
    if st.st_gid != gid or _mode(st) & 0o050 != 0o050:
        raise PermissionError(f"root lacks had_sks group r-x: {root}")


def collect_manifest(canonical_root, attempt_root, gid: int):
    """Collect only canonical direct *.root symlinks into attempt_root."""
    canonical_root = Path(canonical_root).absolute()
    attempt_root = Path(attempt_root).resolve(strict=True)
    rows = []
    for run_dir in sorted(canonical_root.glob("run[0-9][0-9][0-9][0-9][0-9]")):
        for link in sorted(run_dir.glob("*.root")):
            lst = link.lstat()
            if not stat.S_ISLNK(lst.st_mode):
                continue
            raw = os.readlink(link)
            target = link.resolve(strict=True)
            if not target.is_relative_to(attempt_root):
                continue
            target_lstat = target.lstat()
            if not stat.S_ISREG(target_lstat.st_mode):
                raise ValueError(f"attempt target is not a regular file: {target}")
            target_record = _record(target)
            if target_record["gid"] != gid or target_record["mode"] not in (0o640, 0o644):
                raise PermissionError(f"unexpected target group or mode: {target}")
            _check_directory_chain(link.parent, canonical_root, gid)
            _check_directory_chain(target.parent, attempt_root, gid)
            lock = Path(str(link) + ".lock")
            lock_st = lock.stat()
            if not stat.S_ISREG(lock_st.st_mode) or lock_st.st_gid != gid or stat.S_IMODE(lock_st.st_mode) & 0o040 == 0:
                raise PermissionError(f"lock sidecar is not group-readable: {lock}")
            if link.parent.stat().st_dev != target_record["dev"]:
                raise OSError(f"hardlink would cross filesystems: {link}")
            rows.append({
                "canonical": str(link),
                "link_text": raw,
                "target": str(target),
                "target_stat": target_record,
                "canonical_parent_dev": link.parent.stat().st_dev,
                "lock_path": str(lock),
            })
    inodes = [(r["target_stat"]["dev"], r["target_stat"]["ino"]) for r in rows]
    if len(inodes) != len(set(inodes)):
        raise ValueError("duplicate target inode in canonical manifest")
    return {
        "version": 1,
        "canonical_root": str(canonical_root),
        "attempt_root": str(attempt_root),
        "gid": gid,
        "entries": rows,
    }


def _validate_entry(row, canonical_root: Path, attempt_root: Path, gid: int, fix_mode_0644: bool):
    link = Path(row["canonical"])
    target = Path(row["target"])
    if not link.is_relative_to(canonical_root) or not target.is_relative_to(attempt_root):
        raise ValueError("manifest path escaped its root")
    _check_directory_chain(link.parent, canonical_root, gid)
    _check_directory_chain(target.parent, attempt_root, gid)
    if link.parent.stat().st_dev != target.stat().st_dev:
        raise OSError(f"hardlink would cross filesystems: {link}")

    target_st = target.lstat()
    if not stat.S_ISREG(target_st.st_mode):
        raise ValueError(f"attempt target is not a regular file: {target}")
    expected = row["target_stat"]
    actual = _record(target)
    for key in ("dev", "ino", "size", "mtime_ns", "uid", "gid"):
        if actual[key] != expected[key]:
            raise RuntimeError(f"attempt target identity changed ({key}): {target}")
    expected_mode = expected["mode"]
    allowed_modes = {expected_mode}
    if fix_mode_0644 and expected_mode == 0o644:
        allowed_modes.add(0o640)
    if actual["mode"] not in allowed_modes:
        raise RuntimeError(f"attempt target mode changed: {target}")

    lst = link.lstat()
    if stat.S_ISLNK(lst.st_mode):
        if os.readlink(link) != row["link_text"] or link.resolve(strict=True) != target:
            raise RuntimeError(f"canonical symlink changed: {link}")
    elif stat.S_ISREG(lst.st_mode):
        if not os.path.samestat(lst, target_st):
            raise RuntimeError(f"canonical path is occupied by another file: {link}")
    else:
        raise RuntimeError(f"canonical path is neither the expected symlink nor regular file: {link}")

    lock = Path(row["lock_path"])
    lock_st = lock.stat()
    if not stat.S_ISREG(lock_st.st_mode) or lock_st.st_gid != gid or stat.S_IMODE(lock_st.st_mode) & 0o040 == 0:
        raise PermissionError(f"lock sidecar is not group-readable: {lock}")


@contextmanager
def _exclusive_lock(path: Path):
    with path.open("rb") as stream:
        try:
            fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError(f"canonical output lock is held: {path}") from error
        try:
            yield
        finally:
            fcntl.flock(stream.fileno(), fcntl.LOCK_UN)


def preflight_manifest(manifest, *, gid: int, fix_mode_0644: bool = False, check_locks: bool = True):
    canonical_root = Path(manifest["canonical_root"]).absolute()
    attempt_root = Path(manifest["attempt_root"]).resolve(strict=True)
    if manifest.get("gid") != gid:
        raise PermissionError("manifest group does not match had_sks")
    entries = manifest.get("entries")
    if not isinstance(entries, list) or not entries:
        raise ValueError("manifest has no entries")
    seen = set()
    for row in entries:
        _validate_entry(row, canonical_root, attempt_root, gid, fix_mode_0644)
        identity = (row["target_stat"]["dev"], row["target_stat"]["ino"])
        if identity in seen:
            raise ValueError("duplicate target inode in manifest")
        seen.add(identity)
        if check_locks:
            with _exclusive_lock(Path(row["lock_path"])):
                pass
    return len(entries)


def apply_manifest(manifest, *, gid: int, fix_mode_0644: bool, receipt_path):
    """Replace each expected symlink with a same-inode hardlink, retaining sources."""
    count = preflight_manifest(manifest, gid=gid, fix_mode_0644=fix_mode_0644)
    receipt_path = Path(receipt_path).resolve()
    if any(receipt_path.is_relative_to(root) for root in (Path("/group"), Path("/gpfs/group"))):
        raise ValueError("receipt must stay outside group storage")
    receipt_path.parent.mkdir(parents=True, exist_ok=True)
    with receipt_path.open("x", encoding="utf-8") as receipt:
        os.fchmod(receipt.fileno(), 0o600)
        receipt.write(json.dumps({"event": "begin", "count": count}) + "\n")
        receipt.flush()
        os.fsync(receipt.fileno())
        canonical_root = Path(manifest["canonical_root"]).absolute()
        attempt_root = Path(manifest["attempt_root"]).resolve(strict=True)
        for index, row in enumerate(manifest["entries"], 1):
            link = Path(row["canonical"])
            target = Path(row["target"])
            lock = Path(row["lock_path"])
            with _exclusive_lock(lock):
                _validate_entry(row, canonical_root, attempt_root, gid, fix_mode_0644)
                lst = link.lstat()
                if stat.S_ISLNK(lst.st_mode):
                    temporary = link.with_name(f".{link.name}.materialize.{os.getpid()}.{uuid.uuid4().hex}")
                    os.link(target, temporary, follow_symlinks=False)
                    try:
                        if os.readlink(link) != row["link_text"] or not os.path.samestat(temporary.stat(), target.stat()):
                            raise RuntimeError(f"pre-replace race detected: {link}")
                        os.replace(temporary, link)
                    finally:
                        if temporary.exists() or temporary.is_symlink():
                            temporary.unlink()
                current = link.lstat()
                if not stat.S_ISREG(current.st_mode) or not os.path.samestat(current, target.stat()):
                    raise RuntimeError(f"post-replace inode check failed: {link}")
                if fix_mode_0644 and _mode(current) == 0o644:
                    os.chmod(link, 0o640)
                    current = link.stat()
                result = {
                    "event": "verified",
                    "index": index,
                    "canonical": str(link),
                    "target": str(target),
                    "dev": current.st_dev,
                    "ino": current.st_ino,
                    "mode": _mode(current),
                }
                receipt.write(json.dumps(result, sort_keys=True) + "\n")
                receipt.flush()
                os.fsync(receipt.fileno())
        receipt.write(json.dumps({"event": "complete", "count": count}) + "\n")
        receipt.flush()
        os.fsync(receipt.fileno())
    return count


def _sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--expected-count", required=True, type=int)
    parser.add_argument("--expected-sha256", required=True)
    parser.add_argument("--fix-mode-0644", action="store_true")
    parser.add_argument("--apply", action="store_true", help="perform approved hardlink replacements")
    parser.add_argument("--confirmed-writers-quiescent", action="store_true")
    parser.add_argument("--receipt")
    args = parser.parse_args(argv)
    path = Path(args.manifest)
    if _sha256(path) != args.expected_sha256:
        parser.error("manifest digest does not match the approved digest")
    manifest = json.loads(path.read_text(encoding="utf-8"))
    gid = grp.getgrnam("had_sks").gr_gid
    if len(manifest.get("entries", [])) != args.expected_count:
        parser.error("manifest count does not match the approved count")
    try:
        if args.apply:
            if not args.confirmed_writers_quiescent:
                parser.error("--apply requires --confirmed-writers-quiescent")
            if not args.receipt:
                parser.error("--apply requires a private --receipt path")
            receipt_path = Path(args.receipt).resolve()
            private_scratch = (Path.home() / ".private" / "ai" / "scratch").resolve()
            if not receipt_path.is_relative_to(private_scratch):
                parser.error("--receipt must be inside owner-only private HOME scratch")
            count = apply_manifest(
                manifest, gid=gid, fix_mode_0644=args.fix_mode_0644,
                receipt_path=receipt_path,
            )
            print(f"materialized={count}; attempt ROOTs retained")
        else:
            count = preflight_manifest(
                manifest, gid=gid, fix_mode_0644=args.fix_mode_0644,
                check_locks=False,
            )
            print(f"dry_run=pass; entries={count}; metadata checked; no group files or locks changed")
    except (OSError, ValueError, RuntimeError, PermissionError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
