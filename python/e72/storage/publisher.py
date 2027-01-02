"""Atomic publication of an approved E72 ROOT candidate."""
from __future__ import annotations

import hashlib
from pathlib import Path

from common.lib import config
from ..provenance.history import append_event, read_events
from ..workflow.locking import lock_run
from .promotion import PromotionError, check_promotion, evidence_digest


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _root_healthy(path: Path) -> bool:
    try:
        from ROOT import TFile
    except ImportError as exc:
        raise PromotionError("PyROOT is required to verify ROOT health") from exc
    root_file = TFile.Open(str(path), "READ")
    if not root_file:
        return False
    try:
        return not root_file.IsZombie() and root_file.IsOpen()
    finally:
        root_file.Close()


def _alias_for(root: Path, data_dir: Path) -> Path:
    run_tag = root.parent.name
    suffix = root.name[len(run_tag) + 1 : -5]
    component = suffix.split("_", 1)[0]
    if component == "TPC":
        alias_name = f"{run_tag}_TPC.root"
    elif component == "D5G4":
        raise PromotionError("D5G4 has no DATA_DIR alias")
    else:
        alias_name = f"{run_tag}_{component}.root"
    return data_dir / alias_name


def publish(document: object, history_dir: Path) -> dict:
    """Recheck evidence while locked, then atomically publish ROOT and alias."""
    if not isinstance(document, dict):
        raise PromotionError("top-level JSON value must be an object")
    candidate = document.get("candidate")
    if not isinstance(candidate, dict):
        raise PromotionError("candidate is required")
    run = candidate.get("run")
    component = document.get("component")
    dependency = {"beam_tracking": "beamtracking", "bcin": "bcin", "bcout": "bcout", "d5": "d5"}.get(component, "hodo")
    lock_dir = Path(config.SCRATCH_DIR) / ".promotion-locks"
    event_base = {"kind": "promotion", "run": run, "component": component,
                  "candidate_digest": evidence_digest(document)}
    with lock_run(run, dependency, lock_dir=lock_dir):
        append_event(history_dir, {**event_base, "status": "started"})
        try:
            checked = check_promotion(document, for_publish=True)
            digest = _sha256(Path(checked["candidate_root"]))
            if digest != candidate.get("root_sha256"):
                raise PromotionError("candidate ROOT sha256 does not match evidence")
            if not _root_healthy(Path(checked["candidate_root"])):
                raise PromotionError("candidate ROOT is unhealthy")
            decisions = [event.get("decision") for event in read_events(history_dir)
                         if event.get("kind") == "human_approval"
                         and event.get("candidate_digest") == event_base["candidate_digest"]
                         and event.get("decision") in {"approve", "reject"}]
            # Only machine-checked DSTs may proceed without a human decision.
            if component == "dst":
                tags = ("TPCHitBcOut", "TPCHelix", "TPCTracking", "KpScattering", "PidSample", "TPCHelixHTOF")
                target = Path(checked["formal_root_path"])
                if (target.name not in {f"run{run:05d}_{tag}.root" for tag in tags}
                        or document.get("data_link_path") != str(Path(config.DATA_DIR) / target.name)):
                    raise PromotionError("DST destination does not match a canonical DST output")
            if (not decisions and component != "dst") or (decisions and decisions[-1] != "approve"):
                raise PromotionError("no human approval remains valid for this candidate digest")
            root = Path(checked["formal_root_path"])
            alias = Path(document.get("data_link_path", _alias_for(root, Path(config.DATA_DIR))))
            if document.get("component") in {"bcin", "bcout", "d5"}:
                from .publication_transaction import publish_group
                for member in document.get("dc_group", []):
                    source = Path(member.get("root_path", ""))
                    expected = member.get("root_sha256")
                    if not source.is_file() or not isinstance(expected, str) or _sha256(source) != expected or not _root_healthy(source):
                        raise PromotionError("a BcIn/BcOut/D5 candidate failed digest or ROOT health verification")
                result = publish_group(document, history_dir)
                append_event(history_dir, {**event_base, "status": "success", "transaction": result["transaction"],
                                           "current_path": result["current_path"]})
                return result
            from .publication_transaction import publish_single
            result = publish_single(document, history_dir)
            append_event(history_dir, {**event_base, "status": "success", "root_sha256": digest,
                                       "formal_root_path": str(root), "data_link_path": str(alias)})
            return result
        except BaseException as exc:
            append_event(history_dir, {**event_base, "status": "failure", "error": type(exc).__name__})
            raise
