"""Check the public wiki boundary without printing matched private text."""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
from pathlib import Path

RULES = {
    "internal_path": r"/home/|/gpfs/|/group/had/|/run/user/|/hsm/|/ghi/",
    "host": r"(?<![A-Za-z0-9_])cw0[1-8](?![A-Za-z0-9_])",
    "process_or_session": r"(?<![A-Za-z0-9_])PID\s*[:=]?\s*\d+|(?<![A-Za-z0-9_])tmux(?![A-Za-z0-9_])",
    "execution_instruction": r"(?<![A-Za-z0-9_])(?:bsub|bkill|ssh)(?![A-Za-z0-9_])|\x60{3}(?:bash|sh|shell|console)\b",
    "agent_or_permission_rule": r"AGENTS\.md|dangerously-skip-permissions|--yolo|--full-auto|--allow-all-tools|--yes-always|本人.{0,8}承認|(?:依頼|指示).{0,12}(?:許可|承認)",
    "private_service_link": r"docs\.google\.com/spreadsheets/d/|hooks\.slack\.com/services/",
    "runtime_metadata": r"owner_token|worker_execution|hold_id|subject_sha|heartbeat\.json|transport_checked_at",
    "specific_run": r"(?<![A-Za-z0-9_])run\s*\d{3,6}(?!\d)",
    "credential_shape": r"xox[baprs]-[A-Za-z0-9-]{12,}|xapp-[A-Za-z0-9-]{16,}",
}
COMPILED = {name: re.compile(pattern, re.IGNORECASE) for name, pattern in RULES.items()}
IMAGE_SUFFIXES = {".png", ".jpg", ".jpeg", ".svg", ".gif"}
PRIVATE_DIRECTORIES = {".work", ".private", ".pytest_cache", "__pycache__"}
PRIVATE_FILES = {"AGENTS.md", "CLAUDE.md", "CLAUDE.local.md"}


def finding(path: str, line: int, rule: str) -> dict:
    return {"file": path, "line": line, "rule": rule}


def scan_text(path: str, text: str, *, allow_private_ignore_names: bool = False) -> list[dict]:
    result = []
    for number, line in enumerate(text.splitlines(), 1):
        if allow_private_ignore_names and line.strip().lstrip("/") in PRIVATE_FILES:
            continue
        for rule, pattern in COMPILED.items():
            if pattern.search(line):
                result.append(finding(path, number, rule))
    return result


def _kind(path: str) -> str:
    parts = Path(path).parts
    if any(part in PRIVATE_DIRECTORIES for part in parts) or Path(path).name in PRIVATE_FILES:
        return "private"
    if path == ".gitignore":
        return "ignore"
    if Path(path).suffix.lower() == ".md":
        return "text"
    if Path(path).suffix.lower() in IMAGE_SUFFIXES:
        return "image"
    return "unexpected"


def scan_worktree(root: Path) -> list[dict]:
    result = []
    for base, directories, names in os.walk(root, followlinks=False):
        here = Path(base)
        for name in directories[:]:
            path = here / name
            relative = path.relative_to(root).as_posix()
            if name == ".git":
                directories.remove(name)
            elif path.is_symlink() or name in PRIVATE_DIRECTORIES:
                result.append(finding(relative, 0, "private_directory_or_symlink"))
                directories.remove(name)
        for name in names:
            path = here / name
            relative = path.relative_to(root).as_posix()
            kind = _kind(relative)
            if path.is_symlink():
                result.append(finding(relative, 0, "symlink"))
            elif kind in ("text", "ignore"):
                result.extend(scan_text(
                    relative, path.read_text(encoding="utf-8"),
                    allow_private_ignore_names=kind == "ignore",
                ))
            elif kind != "image":
                result.append(finding(relative, 0, "unexpected_public_file"))
    return result


def _git(root: Path, *args: str) -> bytes:
    result = subprocess.run(
        ["git", "-C", str(root), *args],
        capture_output=True,
        check=False,
    )
    if result.returncode:
        raise RuntimeError("Cannot inspect the requested local wiki Git snapshot")
    return result.stdout


def scan_git_snapshot(root: Path, revision: str = "index") -> list[dict]:
    result = []
    if revision == "index":
        rows = _git(root, "ls-files", "--stage", "-z").split(b"\0")
    else:
        rows = _git(root, "ls-tree", "-r", "-z", revision).split(b"\0")
    for row in rows:
        if not row:
            continue
        metadata, name_bytes = row.split(b"\t", 1)
        path = name_bytes.decode("utf-8")
        mode = metadata.split()[0]
        label = path if revision == "index" else revision[:12] + ":" + path
        kind = _kind(path)
        if mode == b"120000":
            result.append(finding(label, 0, "symlink"))
        elif kind in ("private", "unexpected"):
            result.append(finding(label, 0, "unexpected_public_file"))
        elif kind in ("text", "ignore"):
            spec = ":" + path if revision == "index" else revision + ":" + path
            result.extend(scan_text(
                label, _git(root, "show", spec).decode("utf-8"),
                allow_private_ignore_names=kind == "ignore",
            ))
    return result


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--wiki-dir", type=Path,
        default=Path(__file__).resolve().parents[2] / "wiki",
    )
    parser.add_argument("--snapshot", choices=("worktree", "index", "head"), default="worktree")
    parser.add_argument("--history", help="Also inspect commits after this full base SHA")
    args = parser.parse_args(argv)
    if args.snapshot == "worktree":
        violations = scan_worktree(args.wiki_dir)
    else:
        revision = "index" if args.snapshot == "index" else "HEAD"
        violations = scan_git_snapshot(args.wiki_dir, revision)
    if args.history:
        if not re.fullmatch(r"[0-9a-fA-F]{40}", args.history):
            parser.error("--history requires a full base SHA")
        commits = _git(args.wiki_dir, "rev-list", args.history + "..HEAD").decode().splitlines()
        if len(commits) > 200:
            parser.error("Limit the requested unpublished history to at most 200 commits")
        for commit in commits:
            violations.extend(scan_git_snapshot(args.wiki_dir, commit))
    print(json.dumps({"ok": not violations, "violations": violations}, ensure_ascii=False))
    return int(bool(violations))


if __name__ == "__main__":
    raise SystemExit(main())
