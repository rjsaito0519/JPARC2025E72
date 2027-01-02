"""Read-only promotion eligibility checks for E72 scratch ROOT candidates."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re

from ..decode.coverage import CoverageError, check_coverage


class PromotionError(ValueError):
    """Promotion evidence is incomplete or inconsistent."""


_HASH = re.compile(r"^[0-9a-f]{64}$")
_GROUP = {"bcin": "dc", "bcout": "dc", "d5": "dc"}


def _need(condition: bool, message: str) -> None:
    if not condition:
        raise PromotionError(message)


def _identity(record: dict) -> dict:
    keys = ("run", "particle", "generation", "input_sha256", "conf_sha256",
            "param_sha256", "binary_sha256")
    result = {key: record.get(key) for key in keys}
    _need(isinstance(result["run"], int) and not isinstance(result["run"], bool) and result["run"] > 0, "run must be a positive integer")
    _need(isinstance(result["particle"], str) and bool(result["particle"].strip()), "particle is required")
    _need(isinstance(result["generation"], str) and bool(result["generation"].strip()), "generation is required")
    for key in keys[3:]:
        _need(isinstance(result[key], str) and _HASH.fullmatch(result[key]) is not None, f"{key} must be a lowercase SHA-256")
    return result


def _scratch_run_root(value: object, run: int, generation: str) -> Path:
    _need(isinstance(value, str) and value != "", "candidate.root_path is required")
    path = Path(value)
    parts = path.parts
    _need(path.is_absolute(), "candidate path must be absolute")
    _need("study" not in parts and "scratch" in parts, "candidate must be in scratch; study is forbidden")
    _need(f"run{run:05d}" in parts, "candidate path must name the target run")
    _need(generation in parts, "candidate path must name the target generation")
    _need(path.suffix.lower() == ".root", "candidate path must be a ROOT file")
    return path


def _no_collision(path: Path) -> None:
    # Inspect existing ancestors and the leaf without following links.
    for item in (path, *path.parents):
        _need(not item.is_symlink(), "formal ROOT destination path contains an existing link")
    _need(not path.exists(), "formal ROOT destination already exists")


def check_promotion(document: object) -> dict:
    """Return dry-run eligibility only; never writes or promotes a ROOT file."""
    _need(isinstance(document, dict), "top-level JSON value must be an object")
    _need(document.get("schema") == 1, "schema must be 1")
    _need(document.get("dry_run") is True, "dry_run must be true")
    candidate, adopted = document.get("candidate"), document.get("adopted")
    _need(isinstance(candidate, dict) and isinstance(adopted, dict), "candidate and adopted must be objects")
    ci, ai = _identity(candidate), _identity(adopted)
    _need(ci == ai, "candidate and adopted run/particle/generation/input/conf/Param/binary identity differ")
    component = document.get("component")
    _need(component in {"hodo", "beam_tracking", "bcin", "bcout", "d5", "tpc", "dst"}, "unsupported component")
    if component in _GROUP:
        group = document.get("dc_group")
        _need(isinstance(group, list) and len(group) == 3 and all(isinstance(item, dict) for item in group), "BcIn/BcOut/D5 require one complete dc_group decision")
        _need({item.get("component") for item in group} == {"bcin", "bcout", "d5"}, "BcIn/BcOut/D5 group members are incomplete or duplicated")
        generations = {item.get("generation") for item in group}
        _need(len(group) == 3 and generations == {ci["generation"]}, "BcIn/BcOut/D5 generation mismatch")
        _need(all(item.get("run") == ci["run"] and item.get("particle") == ci["particle"] for item in group), "BcIn/BcOut/D5 run or particle mismatch")
        _need(all(isinstance(item.get("qa"), dict) and item["qa"].get("passed") is True for item in group), "all BcIn/BcOut/D5 QA must pass")
    for label, record in (("candidate", candidate), ("adopted", adopted)):
        qa = record.get("qa")
        _need(isinstance(qa, dict) and qa.get("passed") is True, f"{label} QA must pass")
    if component in {"hodo", "beam_tracking"}:
        ca, aa = candidate.get("approval"), adopted.get("approval")
        for label, approval in (("candidate", ca), ("adopted", aa)):
            _need(isinstance(approval, dict) and approval.get("approved") is True and isinstance(approval.get("record"), str) and bool(approval["record"].strip()), f"{label} human approval record is required")
        _need(ca == aa, "candidate and adopted human approval records differ")
    else:
        _need(candidate.get("machine_check") is True and adopted.get("machine_check") is True, "candidate and adopted machine checks must pass")
    coverage = check_coverage(candidate.get("coverage"))
    adopted_coverage = check_coverage(adopted.get("coverage"))
    _need(coverage["evidence_consistent"] is True and adopted_coverage["evidence_consistent"] is True, "candidate or adopted coverage evidence is inconsistent")
    _need(coverage == adopted_coverage, "candidate and adopted coverage evidence differ")
    candidate_root = _scratch_run_root(candidate.get("root_path"), ci["run"], ci["generation"])
    formal = document.get("formal_root_path")
    _need(isinstance(formal, str) and Path(formal).suffix.lower() == ".root", "formal_root_path must be a ROOT path")
    formal_path = Path(formal)
    _need(formal_path.is_absolute(), "formal_root_path must be absolute")
    _no_collision(formal_path)
    return {"schema": 1, "read_only": True, "eligible": True, "published": False,
            "component": component, "identity": ci, "candidate_root": str(candidate_root),
            "formal_root_path": str(formal_path), "coverage": coverage,
            "approval_checked": component in {"hodo", "beam_tracking"},
            "formal_root_written": False}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Check E72 scratch ROOT promotion eligibility (read only)")
    parser.add_argument("evidence", type=Path, help="promotion evidence JSON")
    args = parser.parse_args(argv)
    try:
        result = check_promotion(json.loads(args.evidence.read_text(encoding="utf-8")))
    except (OSError, UnicodeError, json.JSONDecodeError, CoverageError, PromotionError) as exc:
        print(json.dumps({"schema": 1, "read_only": True, "eligible": False, "published": False, "error": str(exc)}, ensure_ascii=False))
        return 2
    print(json.dumps(result, ensure_ascii=False, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
