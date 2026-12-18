"""Human acceptance of warning-bearing, completed D5 final QA.

Preparing a preview never writes state or adopts parameters. Acceptance keeps
the native subject, input, QA-delivery and approval checks.
"""
from __future__ import annotations

import importlib
import sys
from pathlib import Path

from . import calib_approval, calib_lanes, calib_recovery, d5_manual_review
from .calib_state_io import locked_path


def _eligible(state):
    if not isinstance(state, dict):
        return False
    plan = state.get("plan") or {}
    steps = plan.get("steps") or []
    index = state.get("index")
    hold = state.get("hold") or {}
    return (
        state.get("status") == calib_approval.STATUS_AWAITING
        and state.get("finished") is True and calib_approval.is_process_complete(state)
        and state.get("approval_mode") != "auto" and not plan.get("auto")
        and not state.get("stop_requested") and not state.get("hold_requested")
        and not state.get("d5_manual_review")
        and type(index) is int and index >= 0 and index == len(steps) - 1
        and all(isinstance(row, dict) and row.get("name") == "d5_pass" for row in steps)
        and state.get("step") == "d5_pass"
        and (state.get("opts") or {}) == (steps[index].get("opts") or {})
        and hold.get("source") == "exit_check" and hold.get("step") == "d5_pass"
        and hold.get("index") == index and hold.get("id")
        and hold.get("lane") in (None, "", "d5")
        and hold.get("decision") in (None, "continue")
        and state.get("rc") == 3 and hold.get("rc") == 3
    )


def preview(run, state):
    """Return current bound manual-review metadata, or None; never write."""
    try:
        if not _eligible(state) or state.get("run", int(run)) != int(run):
            return None
        reason = d5_manual_review.normalize_reason((state.get("hold") or {}).get("reason"))
        evidence = d5_manual_review.build(run, calib_approval.particle_suffix(state)[1], reason)
        proposal = calib_approval.d5_manual_review_proposal(run, state, evidence)
        subject = calib_approval.build_subject(run, proposal)
        if (calib_approval.subject_missing(subject)
                or calib_approval.missing_slack_qa_deliveries(run, subject)):
            return None
        return {
            "evidence": evidence,
            "evidence_sha": calib_approval.subject_sha(evidence),
            "warning": d5_manual_review.warning(evidence),
            "subject_sha": calib_approval.subject_sha(calib_approval.build_subject(run, state)),
        }
    except (OSError, ValueError, TypeError, KeyError, IndexError, AttributeError):
        return None


def _dispatcher():
    scripts = str(Path(__file__).resolve().parents[2] / "calibration" / "scripts")
    if scripts not in sys.path:
        sys.path.insert(0, scripts)
    return importlib.import_module("calib_dispatch")


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def apply_final_manual_accept(run, expected_subject_sha, evidence_sha, user_id):
    """Accept exactly the final QA viewed by a human, through native approval."""
    _require(bool(expected_subject_sha and evidence_sha and user_id),
             "final D5 acceptance requires viewed subject, evidence and human identity")
    run = int(run)
    cd = _dispatcher()
    state, lane = cd.resolve_approval_state(run, expected_subject_sha=expected_subject_sha)
    _require(isinstance(state, dict) and lane == "d5",
             "D5 final review changed; reload the latest warning-bearing QA")
    path = cd.state_path(run, lane=lane)
    authority_path = path.parent / "worker_authority.json"
    # Serialize against both execution claims and state/approval operations.
    with locked_path(authority_path), locked_path(path):
        state = cd.read_state_file(path) or {}
        _require(_eligible(state), "D5 is no longer awaiting this final manual review")
        parent = cd.read_state(run, lane="") or {}
        _require(not parent.get("stop_requested")
                 and (parent.get("hold") or {}).get("decision") != "stop",
                 "the calibration has an explicit stop request")
        current_subject = calib_approval.build_subject(run, state)
        _require(calib_approval.subject_sha(current_subject) == expected_subject_sha,
                 "D5 final subject changed; reload the latest QA")
        authority = calib_recovery.authority(run, lane)
        execution = state.get("worker_execution") or {}
        _require(
            authority.get("phase") == "stopped"
            and execution.get("generation") and execution.get("execution_id")
            and execution.get("run") == run and execution.get("lane") == lane
            and authority.get("run") == run and authority.get("lane") == lane
            and all(authority.get(key) == execution.get(key)
                    for key in ("generation", "execution_id"))
            and calib_lanes.process_status(authority.get("owner")) == "dead",
            "D5 worker is active, unverified or superseded; no acceptance",
        )
        current = preview(run, state)
        _require(current is not None and current["subject_sha"] == expected_subject_sha
                 and current["evidence_sha"] == evidence_sha,
                 "viewed D5 evidence or delivered QA changed; no acceptance")
        proposal = calib_approval.d5_manual_review_proposal(run, state, current["evidence"])
        subject = calib_approval.build_subject(run, proposal)
        _require(not calib_approval.subject_missing(subject)
                 and not calib_approval.missing_slack_qa_deliveries(run, subject),
                 "current D5 final inputs or delivered QA are incomplete")
        expected = calib_approval.subject_sha(subject)
        proposal["updated_at"] = cd.utc_now()
        for key in ("gate_waiter", "gate_waiter_pid", "gate_waiter_owner"):
            proposal.pop(key, None)
        cd.write_state(run, proposal, lane=lane)
        calib_approval.append_approval_journal(run, {
            "event": "d5_manual_finish", "lane": lane, "user_id": user_id,
            "hold_id": (state.get("hold") or {}).get("id"),
            "original_subject_sha": expected_subject_sha, "evidence_sha": evidence_sha,
            "end": proposal["d5_manual_end"], "warning": current["warning"],
        })
    # Native approval reacquires its own state lock and rechecks the subject.
    try:
        cd.do_approve({"run": run}, current["warning"], "slack", user_id,
                      expected_subject_sha=expected)
    except SystemExit as exc:
        if exc.code not in (None, 0):
            raise
    return cd.read_state_file(path), lane
