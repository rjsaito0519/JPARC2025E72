"""Read-only promotion eligibility checks for E72 scratch ROOT candidates."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import stat

from common.lib import config
from ..decode.coverage import CoverageError, check_coverage
from ..provenance.dependencies import evaluate


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def evidence_digest(document: object) -> str:
    payload = json.dumps(document, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


class PromotionError(ValueError):
    """Promotion evidence is incomplete or inconsistent."""


_HASH = re.compile(r"^[0-9a-f]{64}$")
_GENERATION = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$")
_GROUP = {"bcin", "bcout", "d5"}


def _need(condition: bool, message: str) -> None:
    if not condition:
        raise PromotionError(message)


def _identity(record: dict) -> dict:
    keys = ("run", "particle", "generation", "input_sha256", "conf_sha256",
            "param_sha256", "binary_sha256")
    result = {key: record.get(key) for key in keys}
    _need(isinstance(result["run"], int) and not isinstance(result["run"], bool) and result["run"] > 0, "run must be a positive integer")
    _need(isinstance(result["particle"], str) and bool(result["particle"].strip()), "particle is required")
    _need(isinstance(result["generation"], str) and _GENERATION.fullmatch(result["generation"]) is not None, "generation is invalid")
    for key in keys[3:]:
        _need(isinstance(result[key], str) and _HASH.fullmatch(result[key]) is not None, f"{key} must be a lowercase SHA-256")
    return result


def _no_symlink_path(path: Path, root: Path) -> None:
    current = root
    _need(not root.is_symlink(), "configured storage root is a link")
    try:
        relative = path.relative_to(root)
    except ValueError as exc:
        raise PromotionError("path escapes configured storage root") from exc
    for part in relative.parts:
        current = current / part
        _need(not current.is_symlink(), "storage path contains a symbolic link")


def _scratch_candidate(value: object, run: int, generation: str) -> Path:
    _need(isinstance(value, str) and value != "", "candidate.root_path is required")
    root = Path(config.SCRATCH_DIR).absolute()
    path = Path(value)
    expected = root / f"run{run:05d}" / generation
    _need(path.is_absolute() and path.parent == expected, "candidate must be directly under its configured run/generation directory")
    _need(path.suffix.lower() == ".root", "candidate path must be a ROOT file")
    _no_symlink_path(path, root)
    try:
        info = path.lstat()
    except OSError as exc:
        raise PromotionError("candidate ROOT file does not exist") from exc
    _need(stat.S_ISREG(info.st_mode), "candidate must be a regular ROOT file")
    return path


def _formal_destination(value: object, run: int, *, allow_existing: bool = False) -> Path:
    _need(isinstance(value, str) and value != "", "formal_root_path is required")
    root = Path(config.DECODE_DIR).absolute()
    path = Path(value)
    _need(path.is_absolute() and path.parent == root / f"run{run:05d}", "formal destination must be directly under configured DECODE_DIR/runXXXXX")
    _need(path.suffix.lower() == ".root", "formal_root_path must be a ROOT path")
    _no_symlink_path(path, root)
    if path.exists() or path.is_symlink():
        _need(allow_existing and path.is_file() and not path.is_symlink(), "formal ROOT destination already exists or is unsafe")
    return path


def _dependency_check(document: object, component: str) -> dict:
    _need(isinstance(document, dict), "dependencies is required")
    mapping = document.get("component_nodes")
    _need(isinstance(mapping, dict), "dependencies.component_nodes is required")
    nodes = mapping.get(component)
    _need(isinstance(nodes, list) and nodes and all(isinstance(node, str) and node for node in nodes), "dependencies must name one or more nodes for the target component")
    try:
        result = evaluate({key: value for key, value in document.items() if key != "component_nodes"})
    except (TypeError, ValueError) as exc:
        raise PromotionError(f"dependency evidence is invalid: {exc}") from exc
    _need(all(node in result["nodes"] for node in nodes), "component dependency references an unknown node")
    _need(all(result["nodes"][node]["formally_usable"] for node in nodes), "component dependencies are stale or require review")
    return {"nodes": nodes, "impact": result["impact"], "formally_usable": True}


def verify_slack_beam(document: dict, *, check_content: bool = True, adopted: bool = False) -> None:
    """Bind explicit lane decisions to the reviewed ROOTs, never to a Slack message alone."""
    from common.lib import calib_approval as qa, qa_session
    from .publication_transaction import beam_current_path

    pins = document["slack_subjects"]
    _need(isinstance(pins, dict) and set(pins) == _GROUP, "all three Slack subjects are required")
    run = document["candidate"]["run"]
    directory = Path(config.OUTPUT_DIR) / "calib" / f"run{run:05d}" / "lanes"
    snapshots = {}
    for member in document["dc_group"]:
        lane = member["component"]
        path = directory / lane / "calib_dispatch_state.json"
        _need(path.is_file() and not path.is_symlink(), f"{lane} approval state unavailable")
        raw = path.read_bytes()
        snapshots[path] = raw
        state = json.loads(raw)
        if adopted and isinstance(state, dict) and state.get("status") in (
                "running", "stopped", qa.STATUS_AWAITING):
            # A scratch rerun cannot authorize a switch. Retain only the pinned decision.
            event = state.get("last_approval_event")
            _need(not state.get("hold") and not state.get("unverified") and isinstance(event, dict)
                  and event.get("event_id") and event.get("event") == "approve" and event.get("lane") == lane
                  and event.get("via") == "slack" and str(event.get("user_id") or "").strip()
                  and event.get("subject_sha") == pins[lane] and pins[lane], f"{lane} is not approved")
            _need(beam_current_path(run, event.get("suffix")) == beam_current_path(run, member["particle"]),
                  f"{lane} reviewed particle differs")
            journal = directory.parent / "approval_journal.jsonl"
            _need(journal.is_file() and not journal.is_symlink(), "missing approval journal")
            if journal not in snapshots:
                snapshots[journal] = journal.read_bytes()
            history = snapshots[journal]
            _need(history.endswith(b"\n"), "incomplete approval journal")
            latest = None
            for line in history.splitlines():
                row = json.loads(line)
                _need(isinstance(row, dict), "invalid approval journal row")
                if row.get("lane") == lane and row.get("event") in ("approve", "revoke"):
                    latest = row
            _need(latest == event, f"{lane} is not approved in journal")
            continue
        _need(isinstance(state, dict) and state.get("status") == qa.STATUS_APPROVED
              and not state.get("hold") and not state.get("unverified"), f"{lane} is not approved")
        approval = state.get("approval")
        _need(isinstance(approval, dict) and approval.get("via") == "slack"
              and bool(str(approval.get("user_id") or "").strip()), f"{lane} lacks a Slack reviewer")
        subject = approval.get("subject")
        _need(isinstance(subject, dict) and approval.get("subject_sha") == pins[lane] == qa.subject_sha(subject),
              f"{lane} Slack subject changed")
        _need(beam_current_path(run, subject.get("suffix")) == beam_current_path(run, member["particle"]),
              f"{lane} reviewed particle differs")
        if adopted:
            # resolve_beam has verified all nine published files. Scratch may be offline.
            continue
        current = qa.build_subject(run, state)
        _need(not qa.subject_missing(current) and qa.approval_subject_matches(approval, current),
              f"{lane} QA is stale")
        decodes = [d for d in subject.get("decodes", []) if isinstance(d, dict)
                   and str(d.get("key")).lower() == lane]
        _need(len(decodes) == 1 and isinstance(decodes[0].get("path"), str), f"{lane} reviewed ROOT missing")
        decode = decodes[0]
        rows = [row for row in subject.get("qa_manifests", []) if isinstance(row, dict)
                and row.get("final") and row.get("required") and row.get("input_token") == decode.get("token")]
        _need(bool(rows) and all(row.get("checks_ok") and row.get("input_identity")
                                 and qa_session.matches_input(row, decode) for row in rows),
              f"{lane} requires a current reviewed ROOT identity")
        if check_content:
            _need(_file_sha256(Path(decode["path"])) == member.get("root_sha256")
                  and all(qa_session.matches_input(row, decode) for row in rows),
                  f"{lane} reviewed ROOT differs from candidate")
    _need(all(path.read_bytes() == raw for path, raw in snapshots.items()), "Slack approval changed during verification")


def check_promotion(document: object, *, for_publish: bool = False) -> dict:
    """Validate promotion evidence; publication mode permits a safe current target."""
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
        _need({item.get("component") for item in group} == _GROUP, "BcIn/BcOut/D5 group members are incomplete or duplicated")
        _need(all(item.get("run") == ci["run"] and item.get("particle") == ci["particle"] and item.get("generation") == ci["generation"] for item in group), "BcIn/BcOut/D5 group identity mismatch")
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
    if component in _GROUP:
        for member in group:
            name = member["component"]
            _need(member.get("input_sha256") == ci["input_sha256"], f"{name} input differs from candidate")
            try:
                member_coverage = check_coverage(member.get("coverage"))
            except CoverageError as exc:
                raise PromotionError(f"{name} coverage: {exc}") from exc
            _need(member_coverage["expected"] == coverage["expected"], f"{name} event count differs from candidate")
            if name == component:
                _need(member_coverage == coverage, f"{name} coverage differs from selected candidate")
    if "slack_subjects" in document:
        _need(component in _GROUP, "slack_subjects requires a Beam triplet")
        verify_slack_beam(document)
    candidate_root = _scratch_candidate(candidate.get("root_path"), ci["run"], ci["generation"])
    artifacts = candidate.get("artifacts")
    if for_publish:
        _need(isinstance(artifacts, dict) and set(artifacts) == {"conf", "yaml"},
              "publish requires candidate.artifacts.conf and candidate.artifacts.yaml path/SHA-256 bindings")
    if artifacts is not None:
        _need(isinstance(artifacts, dict) and set(artifacts) == {"conf", "yaml"},
              "candidate.artifacts must contain exactly conf and yaml")
        for kind in ("conf", "yaml"):
            binding = artifacts[kind]
            _need(isinstance(binding, dict) and isinstance(binding.get("path"), str)
                  and isinstance(binding.get("sha256"), str) and _HASH.fullmatch(binding["sha256"]) is not None,
                  f"candidate.artifacts.{kind} path and SHA-256 are required")
            artifact = Path(binding["path"])
            _need(artifact.is_absolute() and artifact.is_file() and not artifact.is_symlink(),
                  f"candidate.artifacts.{kind} must reference an existing regular file")
            _need(_file_sha256(artifact) == binding["sha256"],
                  f"candidate.artifacts.{kind} SHA-256 mismatch")
        _need(artifacts["conf"]["sha256"] == ci["conf_sha256"],
              "candidate conf artifact SHA-256 differs from conf identity")
    formal_path = _formal_destination(document.get("formal_root_path"), ci["run"], allow_existing=for_publish)
    dependencies = _dependency_check(document.get("dependencies"), component)
    return {"schema": 1, "read_only": True, "eligible": True, "published": False,
            "component": component, "identity": ci, "candidate_root": str(candidate_root),
            "formal_root_path": str(formal_path), "coverage": coverage,
            "dependencies": dependencies, "approval_checked": component in {"hodo", "beam_tracking"},
            "formal_root_written": False, "candidate_digest": evidence_digest(document)}


def resolve_beam(document: object, history_dir: Path) -> dict:
    """Pin one committed triplet without reopening any scratch input."""
    from ..provenance.history import read_events
    from .publication_transaction import beam_current_path, _safe_current

    components = ("bcin", "bcout", "d5")
    _need(isinstance(document, dict) and document.get("component") in components, "expected Beam evidence")
    candidate = document.get("candidate")
    _need(isinstance(candidate, dict), "candidate is required")
    identity = _identity(candidate)
    run, particle = identity["run"], identity["particle"]
    digest = evidence_digest(document)
    link = beam_current_path(run, particle)
    base = Path(config.DECODE_DIR).absolute() / f"run{run:05d}"
    generation = base / ".e72-publications" / digest
    _need(not base.is_symlink() and not generation.parent.is_symlink()
          and _safe_current(link) == generation, "Beam generation is not current")

    def metadata(path):
        _need(not path.is_symlink() and path.is_file(), f"missing or indirect metadata: {path}")
        value = json.loads(path.read_text(encoding="utf-8"))
        _need(isinstance(value, dict), "invalid Beam metadata")
        return value

    journal = metadata(Path(history_dir) / "transactions" / f"{digest}.json")
    _need(journal.get("phase") == "committed" and journal.get("transaction") == digest
          and journal.get("run") == run and journal.get("generation") == str(generation),
          "Beam transaction is not committed")
    group = document.get("dc_group")
    _need(isinstance(group, list) and len(group) == 3 and all(isinstance(m, dict) for m in group),
          "invalid Beam group")
    roots = {}
    hashes = {}
    for item in group:
        name = item.get("component")
        _need(name in components and name not in roots and item.get("run") == run
              and item.get("particle") == particle and item.get("generation") == identity["generation"],
              "inconsistent Beam group")
        artifacts = item.get("artifacts")
        _need(isinstance(artifacts, dict), "missing Beam artifacts")
        for ext in ("root", "conf", "yaml"):
            path = generation / f"{name}.{ext}"
            binding = artifacts.get(ext)
            _need(ext == "root" or isinstance(binding, dict), "missing artifact binding")
            expected = item.get("root_sha256") if ext == "root" else binding.get("sha256")
            _need(not path.is_symlink() and path.is_file() and _file_sha256(path) == expected,
                  f"published artifact mismatch: {path.name}")
        roots[name] = str(generation / f"{name}.root")
        hashes[name] = item["root_sha256"]
    _need(metadata(generation / "manifest.json") == {"transaction": digest, "run": run, "members": hashes},
          "Beam manifest mismatch")
    events = [event for event in read_events(history_dir) if event.get("candidate_digest") == digest
              and event.get("run") == run and event.get("component") == document["component"]]
    decisions = [event.get("decision") for event in events if event.get("kind") == "human_approval"]
    _need(decisions and decisions[-1] == "approve", "Beam approval missing or revoked")
    _need(any(event.get("kind") == "promotion" and event.get("status") == "success"
              and event.get("transaction") == digest and event.get("current_path") == str(link)
              for event in events), "missing successful Beam publication")
    if "slack_subjects" in document:
        verify_slack_beam(document, adopted=True)
    _need(_safe_current(link) == generation, "Beam changed during verification")
    return {"read_only": True, "run": run, "particle": particle, "transaction": digest, "roots": roots}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Check eligibility, record a decision, or publish an approved E72 generation")
    parser.add_argument("evidence", type=Path, help="promotion evidence JSON")
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--resolve-beam", action="store_true", help="verify the adopted Beam triplet and return pinned paths")
    modes.add_argument("--dry-run", action="store_true", help="check eligibility without writing")
    modes.add_argument("--publish", action="store_true", help="recheck under lock and publish")
    modes.add_argument("--record-approval", choices=("approve", "reject"), help="record an explicit human decision")
    parser.add_argument("--history-dir", type=Path, help="owner-managed append-only provenance directory")
    parser.add_argument("--reviewer", help="human reviewer identifier for an approval decision")
    parser.add_argument("--decision-record", help="reference to the human decision record")
    args = parser.parse_args(argv)
    try:
        document = json.loads(args.evidence.read_text(encoding="utf-8"))
        if args.resolve_beam:
            if not args.history_dir:
                parser.error("--resolve-beam requires --history-dir")
            result = resolve_beam(document, args.history_dir)
        elif args.record_approval:
            if not args.history_dir or not (args.reviewer or "").strip() or not (args.decision_record or "").strip():
                parser.error("--record-approval requires --history-dir, --reviewer, and --decision-record")
            from ..provenance.history import append_event
            from ..workflow.locking import lock_run
            _need(isinstance(document, dict), "expected an evidence object")
            component = document.get("component")
            _need(component in ("hodo", "beam_tracking", "bcin", "bcout", "d5", "tpc", "dst"), "unsupported component")
            candidate = document.get("candidate")
            _need(isinstance(candidate, dict), "candidate is required")
            identity = _identity(candidate)
            dependency = {"beam_tracking": "beamtracking", "bcin": "bcin", "bcout": "bcout", "d5": "d5"}.get(component, "hodo")
            lock_dir = Path(config.SCRATCH_DIR) / ".promotion-locks"
            with lock_run(identity["run"], dependency, lock_dir=lock_dir):
                if args.record_approval == "reject":
                    # Revocation must still work when the original files are offline.
                    checked = {"candidate_digest": evidence_digest(document),
                               "identity": identity, "component": component}
                else:
                    checked = check_promotion(document)
                    if component in _GROUP:
                        from .publication_transaction import _validate_group
                        _need("root_sha256" in candidate and "artifacts" in candidate,
                              "Beam approval requires candidate ROOT, conf and YAML bindings")
                        _validate_group(document)
                path = append_event(args.history_dir, {"kind": "human_approval", "decision": args.record_approval,
                    "reviewer": args.reviewer, "decision_record": args.decision_record,
                    "candidate_digest": checked["candidate_digest"], "run": checked["identity"]["run"],
                    "component": checked["component"]})
            result = {"approval_recorded": True, "path": str(path), "decision": args.record_approval,
                      "candidate_digest": checked["candidate_digest"]}
        elif args.publish:
            if not args.history_dir:
                parser.error("--publish requires --history-dir")
            from .publisher import publish
            result = publish(document, args.history_dir)
        else:
            result = check_promotion(document)
    except (OSError, UnicodeError, json.JSONDecodeError, CoverageError, PromotionError, ValueError) as exc:
        print(json.dumps({"schema": 1, "read_only": False, "eligible": False, "published": False, "error": str(exc)}, ensure_ascii=False))
        return 2
    print(json.dumps(result, ensure_ascii=False, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
