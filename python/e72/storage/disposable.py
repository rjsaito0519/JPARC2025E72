"""Inspect study storage without following links or changing job state."""
import argparse
import json
import os
import re
from pathlib import Path
import stat
import sys


def _open_dir(name, parent=None):
    return os.open(name, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW, dir_fd=parent)


def _check_directory(fd, before, relative, errors):
    # An unchanged directory does not prove that files are idle or jobs have ended.
    after = os.fstat(fd)
    if (before.st_mtime_ns != after.st_mtime_ns or before.st_ctime_ns != after.st_ctime_ns):
        errors.append({"path": str(relative), "error": "DirectoryChanged", "errno": None})


def _count(parent, name, device, totals, relative, seen, errors):
    run = None
    start = len(errors)
    try:
        info = os.stat(name, dir_fd=parent, follow_symlinks=False)
        if (len(relative.parts) == 2 and stat.S_ISDIR(info.st_mode)
                and info.st_dev == device and re.fullmatch(r"run[0-9]{5,}", name)):
            run = {"path": str(relative), "job_state": "unknown"}
            before = {k: totals[k] for k in ("files", "logical_bytes", "allocated_bytes",
                                            "hardlinked_paths", "skipped")}
        if info.st_dev != device:
            kind = "other_device"
        elif stat.S_ISLNK(info.st_mode):
            kind = "symlink"
        elif stat.S_ISREG(info.st_mode):
            totals["files"] += 1
            totals["logical_bytes"] += info.st_size
            # Allocated bytes are not necessarily reclaimable (e.g. external links).
            key = (device, info.st_ino)
            if info.st_nlink > 1:
                totals["hardlinked_paths"] += 1
                if key in seen:
                    return
                seen.add(key)
            totals["allocated_bytes"] += info.st_blocks * 512
            return
        elif stat.S_ISDIR(info.st_mode):
            child = _open_dir(name, parent)
            try:
                if not os.path.samestat(info, os.fstat(child)):
                    raise OSError("directory changed during inventory")
                for entry in sorted(os.listdir(child)):
                    _count(child, entry, device, totals, relative / entry, seen, errors)
                _check_directory(child, info, relative, errors)
            finally:
                os.close(child)
            return
        else:
            kind = "special_file"
        totals["skipped"] += 1
        totals["skip_reasons"][kind] += 1
    except OSError as exc:
        errors.append({"path": str(relative), "error": type(exc).__name__, "errno": exc.errno})
    finally:
        if run is not None:
            run.update({k: totals[k] - value for k, value in before.items()})
            run["complete"] = len(errors) == start
            totals["runs"].append(run)


def inventory(data_dir, disposable_root):
    """Return sizes by top-level entry and study/runNNNNN directory."""
    root = Path(disposable_root)
    if (not root.is_absolute() or ".." in root.parts
            or root != Path(data_dir) / "disposable_root"):
        raise ValueError("expected DATA_DIR/disposable_root")
    fd = _open_dir(root.anchor)
    try:
        for part in root.parts[1:]:
            child = _open_dir(part, fd)
            os.close(fd)
            fd = child
        root_info = os.fstat(fd)
        device = root_info.st_dev
        rows, errors, seen = [], [], set()
        for name in sorted(os.listdir(fd)):
            row = dict(name=name, runs=[], files=0, logical_bytes=0, allocated_bytes=0,
                       hardlinked_paths=0, skipped=0, job_state="unknown",
                       skip_reasons=dict(other_device=0, symlink=0, special_file=0))
            _count(fd, name, device, row, Path(name), seen, errors)
            rows.append(row)
        _check_directory(fd, root_info, Path("."), errors)
        return {"root": str(root), "entries": rows, "deleted": 0,
                "complete": not errors, "errors": errors,
                "allocation_basis": "regular files, hard links counted at first sorted path only",
                "allocated_bytes": sum(row["allocated_bytes"] for row in rows),
                "logical_bytes": sum(row["logical_bytes"] for row in rows)}
    finally:
        os.close(fd)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--execute", action="store_true",
                        help="refused until job state and shared locks can be verified")
    args = parser.parse_args(argv)
    if args.execute:
        parser.error("job state and shared locks unavailable; nothing deleted")
    try:
        from common.lib import config
        report = inventory(config.DATA_DIR, config.DISPOSABLE_ROOT)
    except (ImportError, OSError, ValueError) as exc:
        print(f"inventory failed: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(report, indent=2))
    return 0 if report["complete"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
