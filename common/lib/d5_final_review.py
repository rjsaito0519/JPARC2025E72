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
        and type((state.get("opts") or {}).get("pass")) is int
        and (
            (state.get("rc") == 0 and not hold)
            or (hold.get("step") == "d5_pass" and hold.get("index") == index
                and hold.get("id") and hold.get("lane") in (None, "", "d5")
                and hold.get("decision") in (None, "continue")
                and ((state.get("rc") == 3 and hold.get("rc") == 3
                      and hold.get("source") == "exit_check")
                     or (state.get("rc") == 0 and hold.get("rc") == 0
                         and hold.get("source") == "step_gate"
                         and hold.get("reason") == "step d5_pass OK; next-step gate")))
        )
    )


def preview(run, state):
    """Return current bound manual-review metadata, or None; never write."""
    try:
        if not _eligible(state) or state.get("run", int(run)) != int(run):
            return None
        reason = (d5_manual_review.THRESHOLD_REASON if state.get("rc") == 0 else
                  d5_manual_review.normalize_reason((state.get("hold") or {}).get("reason")))
        evidence = d5_manual_review.build(
            run, calib_approval.particle_suffix(state)[1], reason,
            expected_pass=(state.get("opts") or {}).get("pass"))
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


def _gate_eligible(state, *, claimed=False):
    """Only an ordinary completed rc=0 gate; technical holds never enter."""
    if not isinstance(state, dict):
        return False
    hold = state.get("hold") or {}
    steps = (state.get("plan") or {}).get("steps") or []
    index = state.get("index")
    request = state.get("d5_manual_accept_request") or {}
    decision_ok = hold.get("decision") is None or (
        claimed and hold.get("decision") == "stop"
        and request.get("hold_id") == hold.get("id"))
    return (
        state.get("status") in ("held", "stopped") and state.get("finished") is not True
        and state.get("rc") == 0 and state.get("step") == "d5_pass"
        and state.get("approval_mode") != "auto" and not (state.get("plan") or {}).get("auto")
        and not state.get("stop_requested") and not state.get("hold_requested")
        and not state.get("d5_manual_review")
        and type(index) is int and 0 <= index < len(steps)
        and all(isinstance(row, dict) and row.get("name") == "d5_pass" for row in steps)
        and (state.get("opts") or {}) == (steps[index].get("opts") or {})
        and type((state.get("opts") or {}).get("pass")) is int
        and hold.get("id") and hold.get("source") == "step_gate"
        and hold.get("step") == "d5_pass" and hold.get("index") == index
        and hold.get("rc") == 0 and hold.get("lane") in (None, "", "d5")
        and hold.get("reason") == "step d5_pass OK; next-step gate"
        and decision_ok
    )


def gate_preview(run, state, *, claimed=False):
    """Read current evidence for a successful gate; do not fit or write."""
    try:
        if not _gate_eligible(state, claimed=claimed) or state.get("run", int(run)) != int(run):
            return None
        evidence = d5_manual_review.build(
            run, calib_approval.particle_suffix(state)[1], d5_manual_review.THRESHOLD_REASON,
            expected_pass=state["opts"]["pass"])
        proposal = calib_approval.d5_manual_review_proposal(run, state, evidence)
        subject = calib_approval.build_subject(run, proposal)
        if (calib_approval.subject_missing(subject)
                or calib_approval.missing_slack_qa_deliveries(run, subject)):
            return None
        return {"evidence": evidence, "sha": calib_approval.subject_sha(evidence),
                "warning": d5_manual_review.warning(evidence)}
    except (OSError, ValueError, TypeError, KeyError, IndexError, AttributeError):
        return None


def _gate_authority(run, state, *, stopped=False):
    authority = calib_recovery.authority(run, "d5")
    execution = state.get("worker_execution") or {}
    _require(execution.get("generation") and execution.get("execution_id")
             and execution.get("run") == run and execution.get("lane") == "d5"
             and all(authority.get(key) == execution.get(key)
                     for key in ("run", "lane", "generation", "execution_id")),
             "D5 worker execution changed or is unverified")
    phase = authority.get("phase")
    status = calib_lanes.process_status(authority.get("owner"))
    _require((phase == "active" and status in ("alive", "dead"))
             or (phase == "stopped" and status == "dead"),
             "D5 worker lifetime is unverified")
    if stopped:
        _require(phase == "stopped" and status == "dead",
                 "D5 gate waiter has not released its execution")
    return authority.get("owner")


def apply_gate_manual_accept(run, hold_id, evidence_sha, user_id, *, stop_wait_s=15.0):
    """End only a viewed rc=0 gate; retain native final approval and fencing."""
    import time
    from . import calib_ops
    from .calib_state_io import write_json
    _require(bool(hold_id and evidence_sha and user_id),
             "D5 warning acceptance requires viewed QA and human identity")
    run = int(run)
    path, state = calib_ops._find_held_state(run, hold_id)
    _require(path is not None and path.parent.name == "d5",
             "D5 gate changed; reload the latest QA")
    cd = _dispatcher()
    authority_path = path.parent / "worker_authority.json"
    claim = {"hold_id": hold_id, "evidence_sha": evidence_sha, "user_id": user_id}
    with locked_path(authority_path), locked_path(path):
        state = cd.read_state_file(path) or {}
        _require(_gate_eligible(state, claimed=True)
                 and (state.get("hold") or {}).get("id") == hold_id,
                 "this is not an ordinary completed D5 gate")
        parent = cd.read_state(run, lane="") or {}
        _require(not parent.get("stop_requested")
                 and (parent.get("hold") or {}).get("decision") != "stop",
                 "the calibration has an explicit stop request")
        previous = state.get("d5_manual_accept_request") or {}
        _require(not previous or all(previous.get(k) == v for k, v in claim.items()),
                 "another person or QA has claimed this gate")
        current = gate_preview(run, state, claimed=True)
        _require(current is not None and current["sha"] == evidence_sha,
                 "viewed D5 evidence or delivered QA changed")
        owner = _gate_authority(run, state)
        state["d5_manual_accept_request"] = dict(claim)
        state["hold"] = dict(state["hold"], decision="stop", user_id=user_id,
                             decided_at=cd.utc_now(),
                             note="警告付き採用のため確認待ちを終了（承認前）")
        state["updated_at"] = cd.utc_now()
        write_json(path, state)
    deadline = time.monotonic() + max(0., min(float(stop_wait_s), 15.))
    while calib_lanes.process_status(owner) == "alive" and time.monotonic() < deadline:
        time.sleep(.2)
    with locked_path(authority_path), locked_path(path):
        state = cd.read_state_file(path) or {}
        _require(_gate_eligible(state, claimed=True)
                 and state.get("d5_manual_accept_request") == claim,
                 "D5 gate or acceptance claim changed")
        parent = cd.read_state(run, lane="") or {}
        _require(not parent.get("stop_requested")
                 and (parent.get("hold") or {}).get("decision") != "stop",
                 "the calibration has an explicit stop request")
        _require(_gate_authority(run, state, stopped=True) == owner,
                 "D5 worker owner changed while ending the gate")
        current = gate_preview(run, state, claimed=True)
        _require(current is not None and current["sha"] == evidence_sha,
                 "D5 evidence or delivered QA changed while ending the gate")
        proposal = calib_approval.d5_manual_review_proposal(run, state, current["evidence"])
        proposal["updated_at"] = cd.utc_now()
        for key in ("gate_waiter", "gate_waiter_pid", "gate_waiter_owner"):
            proposal.pop(key, None)
        subject = calib_approval.build_subject(run, proposal)
        _require(not calib_approval.subject_missing(subject)
                 and not calib_approval.missing_slack_qa_deliveries(run, subject),
                 "current D5 final inputs or delivered QA are incomplete")
        expected = calib_approval.subject_sha(subject)
        cd.write_state(run, proposal, lane="d5")
        calib_approval.append_approval_journal(run, {
            "event": "d5_manual_finish", "lane": "d5", **claim,
            "end": proposal["d5_manual_end"], "warning": current["warning"],
        })
    try:
        cd.do_approve({"run": run}, current["warning"], "slack", user_id,
                      expected_subject_sha=expected)
    except SystemExit as exc:
        if exc.code not in (None, 0):
            raise
    return cd.read_state_file(path), "d5"
