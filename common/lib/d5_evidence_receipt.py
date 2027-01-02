"""Strict D5 evidence-generation and budget-recovery checks.

This module is deliberately separate from d5_residual_translation so a parent
process that imported the older scientific helper can import the new receipt
checks without requiring symbols from that already-loaded module.
"""
import json
import math
from pathlib import Path

from . import config, d5_alignment_proof, dcgeo_scope
from .d5_residual_translation import digest, require

# Exact prior code identities accepted only to preserve a verified cumulative
# translation budget. They never establish current QA/evidence validity.
# Exact science-identical workflow transitions. Each pair is valid only while
# the current workflow has the listed digest; helper and all other inputs stay pinned.
CURRENT_WORKFLOW_EQUIVALENCES = frozenset({
    ("7d993c60848d814516a37ce4f217ddc63104ee82a74834861db0c86b4361d851",
     "04244681d7d42239cad6e05ace79c06570b2123d5c06cdb8ddbe6754a24492bb"),
    # 2026-12-29 adds only a read-only standard-geometry preflight. It does not
    # change probes, fit definitions, acceptance thresholds, or parameter writes.
    ("04244681d7d42239cad6e05ace79c06570b2123d5c06cdb8ddbe6754a24492bb",
     "93eaf8496f1d07aaefabcb75dac576d642c9eed9f4aef96e524a23fd0a4d1966"),
    ("7d993c60848d814516a37ce4f217ddc63104ee82a74834861db0c86b4361d851",
     "93eaf8496f1d07aaefabcb75dac576d642c9eed9f4aef96e524a23fd0a4d1966"),
    # 2027-01-02 seals immutable generations and retains a validated unchanged
    # baseline. Probe/fit definitions, thresholds, and candidate writes are unchanged.
    ("04244681d7d42239cad6e05ace79c06570b2123d5c06cdb8ddbe6754a24492bb",
     "113054fa04baea142a99c47d39531e8ece56355c87c268153def7e7ef50d528d"),
    ("7d993c60848d814516a37ce4f217ddc63104ee82a74834861db0c86b4361d851",
     "113054fa04baea142a99c47d39531e8ece56355c87c268153def7e7ef50d528d"),
})

BUDGET_CODE_PAIRS = frozenset({
    ("ffbb9bf1a60d67487d89fd49c9448f839950bda2386296fd022b77f7a9ed508b",
     "55564312d77658cdb054337bbb195ffdea5606657ea7dd81267de41b65512f1a"),
    ("8d6b97614dc7d7aaf5f9d576d532cf4293188ea9b0c98531cffa206c021e0392",
     "55564312d77658cdb054337bbb195ffdea5606657ea7dd81267de41b65512f1a"),
    # Exact source normalization verified for the 2026-12-28 4586 receipt.
    # This pair is only for cumulative-budget continuity, never current QA validity.
    ("7d993c60848d814516a37ce4f217ddc63104ee82a74834861db0c86b4361d851",
     "55564312d77658cdb054337bbb195ffdea5606657ea7dd81267de41b65512f1a"),
})


def _generation_receipt_is_bound(evidence):
    path_value = evidence.get("receipt_generation_path")
    sha = evidence.get("receipt_generation_sha256")
    if path_value is None and sha is None:
        return True
    try:
        require(isinstance(path_value, str) and isinstance(sha, str) and len(sha) == 64,
                "incomplete immutable generation receipt binding")
        work = Path(evidence["work"]).resolve()
        archive = Path(path_value).resolve()
        require(archive.is_relative_to(work) and archive.name == "translation_receipt.json",
                "immutable generation receipt outside its work directory")
        require(digest(archive) == sha, "immutable generation receipt SHA mismatch")
        archived = json.loads(archive.read_text(encoding="utf-8"))
        current = {key: value for key, value in evidence.items()
                   if key != "receipt_generation_sha256"}
        require(archived == current, "immutable generation receipt content differs")
        return True
    except (OSError, ValueError, KeyError, TypeError, OverflowError):
        return False


def _frozen_position_is_bound(run, particle, evidence, mutable_path, expected_sha):
    """Verify a retained baseline's same-run, same-receipt frozen position proof."""
    try:
        require(evidence.get("run") == int(run) and evidence.get("particle") == particle
                and evidence.get("state") == "checked_no_benefit"
                and evidence.get("acceptance_scope") == "validated_baseline"
                and evidence.get("retained_baseline") is True
                and evidence.get("candidate_accepted") is False
                and evidence.get("applied") is False,
                "position proof exception is not a retained baseline receipt")
        canonical = (Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}"
                     / "d5_position_check.json").resolve()
        require(Path(mutable_path).resolve() == canonical, "mutable position proof path differs")
        work = Path(evidence["work"]).resolve()
        frozen = Path(evidence["baseline_position_evidence"]).resolve()
        require(frozen.is_relative_to(work) and frozen.name == "retained_baseline.position.json",
                "frozen position proof is outside this receipt generation")
        artifacts = evidence["artifacts"]
        frozen_sha = artifacts.get(str(frozen))
        require(isinstance(frozen_sha, str) and frozen_sha == expected_sha and digest(frozen) == expected_sha,
                "same-receipt frozen position proof SHA mismatch")
        proof = json.loads(frozen.read_text(encoding="utf-8"))
        require(proof.get("particle") == particle, "frozen position proof particle differs")
        expected = {"particle": particle, "geometry": proof.get("geometry"), "roots": proof.get("roots")}
        d5_alignment_proof._validate_position(
            proof, expected, d5_alignment_proof.POSITION_TOLERANCE_MM)
        geometry = work / "retained_baseline.geometry"
        require(str(geometry.resolve()) in artifacts and digest(geometry) == artifacts[str(geometry.resolve())]
                and dcgeo_scope.snapshot_text(geometry.read_text(encoding="utf-8")) == proof.get("geometry"),
                "frozen geometry does not match same-receipt position proof")
        inputs = work / "retained_baseline_qa.inputs.json"
        require(str(inputs.resolve()) in artifacts and digest(inputs) == artifacts[str(inputs.resolve())],
                "same-receipt baseline QA input manifest is not intact")
        manifest = json.loads(inputs.read_text(encoding="utf-8"))
        require(manifest.get("identity") == evidence.get("identity")
                and Path(manifest.get("position_proof", "")).resolve() == frozen,
                "frozen position proof is not bound to same-receipt QA inputs")
        roots = manifest.get("roots") or {}
        tokens = {f"{Path(value[0]).name}:{value[1]}:{value[2]}" for value in roots.values()
                  if isinstance(value, list) and len(value) >= 3}
        require(tokens == set((proof.get("roots") or {}).values()),
                "frozen proof does not match same-receipt baseline ROOT tokens")
        return True
    except (OSError, ValueError, KeyError, TypeError, OverflowError):
        return False


def valid_artifacts(run, particle, evidence, *, allow_frozen_position=False):
    try:
        require(_generation_receipt_is_bound(evidence), "immutable generation receipt binding failed")
        artifacts = evidence["artifacts"]
        require(bool(artifacts), "translation artifact evidence missing")
        exceptions = 0
        for path, expected in artifacts.items():
            try:
                if digest(path) == expected:
                    continue
            except (OSError, ValueError, TypeError):
                pass
            if (allow_frozen_position and Path(path).name == "d5_position_check.json"
                    and _frozen_position_is_bound(run, particle, evidence, path, expected)):
                exceptions += 1
                continue
            raise ValueError("translation evidence artifact changed")
        require(exceptions <= 1, "multiple mutable position proof exceptions")
        return True
    except (OSError, ValueError, KeyError, TypeError, OverflowError):
        return False


def valid_current_receipt(run, particle, evidence):
    """Validate current QA, allowing only the exact verified workflow-only transition."""
    try:
        from . import d5_residual_translation as translation
        identity = evidence.get("identity") if isinstance(evidence, dict) else None
        # Preserve the legacy validator's fail-closed behavior for incomplete receipts.
        if not isinstance(identity, dict):
            return translation.validate_current_receipt(run, particle, evidence)
        require(_generation_receipt_is_bound(evidence),
                "immutable generation receipt binding failed")
        repo = Path(__file__).resolve().parents[2]
        current_algorithm = digest(repo / "calibration/scripts/refine_d5_translation.py")
        saved_algorithm = identity.get("algorithm")
        if saved_algorithm != current_algorithm:
            require((saved_algorithm, current_algorithm) in CURRENT_WORKFLOW_EQUIVALENCES,
                    "unrecognized D5 workflow compatibility pair")
            # The old and current workflow sources differ only in non-scientific
            # permission/import handling. Validate the unmodified receipt copy with
            # the existing strict validator after normalizing only that identity field.
            normalized = dict(evidence)
            normalized_identity = dict(identity)
            normalized_identity["algorithm"] = current_algorithm
            normalized["identity"] = normalized_identity
            evidence = normalized
        return translation.validate_current_receipt(run, particle, evidence)
    except (OSError, ValueError, KeyError, TypeError, OverflowError):
        return False


def valid_previous_budget(run, particle, evidence, current_identity):
    """Carry prior cumulative budget without promoting old QA evidence to current."""
    try:
        identity = evidence["identity"]
        saved_pair = (identity.get("algorithm"), identity.get("helper"))
        current_pair = (current_identity.get("algorithm"), current_identity.get("helper"))
        same_workflow = saved_pair == current_pair
        budget_pair = saved_pair in BUDGET_CODE_PAIRS
        verified_transition = (
            saved_pair[1] == current_pair[1]
            and (saved_pair[0], current_pair[0]) in CURRENT_WORKFLOW_EQUIVALENCES
        )
        require(same_workflow or budget_pair or verified_transition,
                "unrecognized prior D5 budget code identity")
        saved_binary = Path(identity.get("binary_path", ""))
        current_binary = Path(current_identity.get("binary_path", ""))
        require(saved_binary.is_file() and current_binary.is_file()
                and (saved_binary.resolve() == current_binary.resolve()
                     or saved_binary.samefile(current_binary))
                and digest(saved_binary) == identity.get("binary")
                and digest(current_binary) == current_identity.get("binary")
                and identity.get("binary") == current_identity.get("binary"),
                "prior D5 budget binary pin differs")
        saved_rest = {key: value for key, value in identity.items()
                      if key not in ("algorithm", "helper", "binary_path")}
        current_rest = {key: value for key, value in current_identity.items()
                        if key not in ("algorithm", "helper", "binary_path")}
        saved_parameters = dict(saved_rest.get("parameters") or {})
        current_parameters = dict(current_rest.get("parameters") or {})
        saved_parameters.pop("DCGEO", None)
        current_parameters.pop("DCGEO", None)
        saved_rest["parameters"] = saved_parameters
        current_rest["parameters"] = current_parameters
        require(saved_rest == current_rest, "prior D5 budget belongs to different inputs")
        require(evidence.get("run") == int(run) and evidence.get("particle") == particle
                and evidence.get("accepted") is True
                and evidence.get("state") in ("applied", "checked_no_benefit"),
                "prior D5 receipt is not a completed accepted evaluation")
        budget = evidence.get("budget_s_total_um")
        require(isinstance(budget, (int, float)) and not isinstance(budget, bool)
                and math.isfinite(budget) and abs(budget) <= 5., "prior D5 budget is invalid")
        if evidence["state"] == "applied":
            require(evidence["applied"] is True and evidence["validation"]["passed"]
                    and all(evidence["validation"]["checks"].values())
                    and evidence["position"]["passed"], "applied translation guards missing")
        else:
            require(evidence.get("applied") is False and evidence.get("improved") is False,
                    "neutral D5 receipt has adoption state")
        return valid_artifacts(run, particle, evidence, allow_frozen_position=True)
    except (OSError, ValueError, KeyError, TypeError, OverflowError):
        return False
