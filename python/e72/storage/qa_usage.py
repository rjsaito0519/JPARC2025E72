"""Measure sealed PDFs in explicitly supplied approved dispatch snapshots.

From myanalysis: python3 -B -m python.e72.storage.qa_usage --root ABS_DIR STATE ...
Optional --dc-archive points to the directory containing archived run folders.
Only exact DC archive links are allowed with this option. This does not
establish current approval, measure history, or estimate total storage per run.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import stat
import sys


def _measure(root, path, archive=None, exec_id=None):
    parts = path.relative_to(root).parts
    if not parts or ".." in parts or path.suffix.lower() != ".pdf":
        raise ValueError("expected a PDF below the selected root")
    flags = os.O_RDONLY | os.O_NOFOLLOW
    fd = os.open(root.anchor, flags | os.O_DIRECTORY)
    try:
        for part in (*root.parts[1:], *parts[:-1]):
            child = os.open(part, flags | os.O_DIRECTORY, dir_fd=fd)
            os.close(fd)
            fd = child
        info = os.stat(parts[-1], dir_fd=fd, follow_symlinks=False)
        if stat.S_ISLNK(info.st_mode) and archive is not None:
            # Build the destination independently. Never open a path from readlink.
            tail = path.parts[-4:]
            if (len(tail) != 4 or not re.fullmatch(r"run[0-9]{5,}", tail[0])
                    or tail[1] != "qa_manifests" or tail[2] != exec_id
                    or not re.fullmatch(r"[A-Za-z0-9_]+", tail[2])):
                raise ValueError("invalid DC seal location")
            expected = archive.joinpath(*tail)
            if os.readlink(parts[-1], dir_fd=fd) != str(expected):
                raise ValueError("unexpected DC archive link")
            result = _measure(archive, expected)
            if not os.path.samestat(info, os.stat(parts[-1], dir_fd=fd, follow_symlinks=False)):
                raise ValueError("DC archive link replaced during measurement")
            return result
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"not a regular PDF: {path}")
        pdf = os.open(parts[-1], flags | os.O_NONBLOCK, dir_fd=fd)
    finally:
        os.close(fd)
    with os.fdopen(pdf, "rb") as stream:
        digest = hashlib.sha256()
        if not os.path.samestat(info, os.fstat(pdf)):
            raise ValueError(f"replaced PDF: {path}")
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
        after = os.fstat(pdf)
        if (info.st_size, info.st_ctime_ns) != (after.st_size, after.st_ctime_ns):
            raise ValueError(f"changed PDF: {path}")
    return (info.st_dev, info.st_ino), info.st_size, digest.hexdigest()[:16]


def usage(root, states, dc_archive=None):
    from common.lib.calib_approval import subject_sha

    bases = (root, dc_archive) if dc_archive is not None else (root,)
    for base in bases:
        if not base.is_absolute() or ".." in base.parts or base == Path(base.anchor):
            raise ValueError("choose an absolute PDF directory below the filesystem root")
    files = {}
    references = 0
    for state in states:
        approval = state["approval"]
        subject = approval["subject"]
        if (state["status"] != "approved" or approval["subject_sha"] != subject_sha(subject)
                or subject["missing"] != [] or not subject["qa_manifests"]):
            raise ValueError("expected an intact approved QA snapshot")
        for row in subject["qa_manifests"]:
            # Chain-final alone would omit the approved PDFs of earlier stages.
            if (row["required"] is not True or row["checks_ok"] is not True
                    or not row["exec_id"] or not row["sealed"]):
                raise ValueError("unverified QA stage")
            for entry in row["sealed"]:
                path = Path(entry["path"])
                if entry["name"] != path.name or entry["exec_id"] != row["exec_id"]:
                    raise ValueError("sealed PDF identity mismatch")
                if dc_archive is not None and row["family"] == "dc" and row["chamber"] in ("bcin", "bcout"):
                    key, size, digest = _measure(root, path, dc_archive, row["exec_id"])
                else:
                    key, size, digest = _measure(root, path)
                if digest != entry["sha"] or files.setdefault(key, (size, digest)) != (size, digest):
                    raise ValueError(f"sealed PDF content mismatch: {path}")
                references += 1
    if not references:
        raise ValueError("no approved PDFs")
    return dict(scope="snapshot_sealed_pdfs", references=references, unique_files=len(files),
                unique_logical_bytes=sum(size for size, _ in files.values()))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--dc-archive", type=Path, help="trusted directory directly above archived run folders")
    parser.add_argument("states", nargs="+", type=Path)
    args = parser.parse_args(argv)
    try:
        states = (json.loads(p.read_text(encoding="utf-8")) for p in args.states)
        report = usage(args.root, states, args.dc_archive)
    except (ImportError, KeyError, OSError, TypeError, ValueError) as exc:
        print(f"QA usage unavailable: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(report, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
