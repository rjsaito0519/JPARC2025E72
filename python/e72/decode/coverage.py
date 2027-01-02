"""Read-only full-statistics evidence check for E72 decode segments."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


class CoverageError(ValueError):
    """Evidence is incomplete, inconsistent, or malformed."""


def _integer(value: object, name: str, *, minimum: int = 0) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise CoverageError(f"{name} must be an integer >= {minimum}")
    return value


def check_coverage(document: object) -> dict:
    """Validate supplied coverage evidence; never opens ROOT or changes files."""
    if not isinstance(document, dict):
        raise CoverageError("top-level JSON value must be an object")
    expected = _integer(document.get("expected"), "expected", minimum=1)
    segments = document.get("segments")
    if not isinstance(segments, list) or not segments:
        raise CoverageError("segments must be a non-empty array")

    intervals = []
    processed_total = saved_total = 0
    for index, segment in enumerate(segments):
        prefix = f"segments[{index}]"
        if not isinstance(segment, dict):
            raise CoverageError(f"{prefix} must be an object")
        start = _integer(segment.get("skip"), f"{prefix}.skip")
        length = _integer(segment.get("max_loop"), f"{prefix}.max_loop", minimum=-1)
        if length == 0 or length < -1 or (length == -1 and index != len(segments) - 1):
            raise CoverageError(f"{prefix}.max_loop must be positive or final sentinel -1")
        if segment.get("split_ok") is not True:
            raise CoverageError(f"{prefix} split failed or was not verified")
        processed = _integer(segment.get("processed"), f"{prefix}.processed")
        saved = _integer(segment.get("saved"), f"{prefix}.saved")
        if saved > processed:
            raise CoverageError(f"{prefix}.saved exceeds processed")
        processed_total += processed
        saved_total += saved
        intervals.append((start, expected if length == -1 else start + length, index))

    intervals.sort()
    cursor = 0
    for start, stop, index in intervals:
        if start >= expected or stop > expected:
            raise CoverageError(f"segments[{index}] interval is outside [0, expected)")
        if start < cursor:
            raise CoverageError(f"segments[{index}] overlaps a prior interval")
        if start > cursor:
            raise CoverageError(f"missing interval [{cursor}, {start})")
        if stop <= start:
            raise CoverageError(f"segments[{index}] has an empty interval")
        cursor = stop
    if cursor != expected:
        raise CoverageError(f"missing interval [{cursor}, {expected})")
    if processed_total != expected:
        raise CoverageError(f"processed total {processed_total} does not equal expected {expected}")
    for start, stop, index in intervals:
        if segments[index]["processed"] != stop - start:
            raise CoverageError(f"segments[{index}] processed count differs from assigned interval")

    merge = document.get("merge")
    if not isinstance(merge, dict) or merge.get("ok") is not True:
        raise CoverageError("merge failed or was not verified")
    root = document.get("root")
    if not isinstance(root, dict) or root.get("checked") is not True or root.get("healthy") is not True:
        raise CoverageError("ROOT health was not positively verified")

    return {"schema": 1, "read_only": True, "evidence_consistent": True,
            "formal_approval": False, "expected": expected,
            "input_processed": processed_total, "saved": saved_total,
            "segments": len(segments), "coverage": [0, expected],
            "merge_verified": True, "root_health_verified": True}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Check E72 full-statistics decode evidence (read only)")
    parser.add_argument("evidence", type=Path, help="JSON evidence file")
    args = parser.parse_args(argv)
    try:
        result = check_coverage(json.loads(args.evidence.read_text(encoding="utf-8")))
    except (OSError, UnicodeError, json.JSONDecodeError, CoverageError) as exc:
        print(json.dumps({"schema": 1, "read_only": True, "evidence_consistent": False,
                          "error": str(exc)}, ensure_ascii=False))
        return 2
    print(json.dumps(result, ensure_ascii=False, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
