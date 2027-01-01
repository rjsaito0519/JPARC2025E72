"""Stable names for runlists built from an explicit ordered run set."""
from __future__ import annotations

import hashlib
import json


def run_set_digest(run_nums, particle=None):
    runs = [int(run) for run in run_nums]
    if not runs or any(run <= 0 for run in runs):
        raise ValueError("run numbers must be a non-empty sequence of positive integers")
    payload = {"runs": runs, "particle": str(particle or "")}
    canonical = json.dumps(payload, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(canonical.encode("ascii")).hexdigest()[:12]


def batch_runlist_name(prefix, run_nums, particle=None):
    runs = [int(run) for run in run_nums]
    if not runs:
        raise ValueError("run numbers must not be empty")
    if len(runs) == 1:
        return f"{prefix}_run{runs[0]:05d}.yml"
    low, high = min(runs), max(runs)
    digest = run_set_digest(runs, particle=particle)
    suffix = f"_{particle}" if particle else ""
    return f"{prefix}_{low:05d}-{high:05d}_{len(runs)}runs{suffix}_{digest}.yml"


def d5_runs_label(run_nums, particle):
    runs = [int(run) for run in run_nums]
    if not runs:
        raise ValueError("run numbers must not be empty")
    suffix = "" if particle == "K" else f"_{particle}"
    if len(runs) == 1:
        return f"{runs[0]:05d}{suffix}"
    low, high = min(runs), max(runs)
    digest = run_set_digest(runs, particle=particle)
    return f"{low:05d}-{high:05d}_{len(runs)}runs{suffix}_{digest}"
