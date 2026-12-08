"""Prove legacy time-validity identities from each observation's original ROOT.

python -m common.lib.hodo_time_validity_migration JOURNAL --round N --root ROOT
The default is a metadata-only dry run. --write scans the pinned ROOT and adds
an atomic sidecar; journal bytes and all physical scores remain untouched.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
from pathlib import Path

from . import hodo_btof_monitor, phc_quality, qa_session


class SourceBoundObservation(dict):
    """Keep derived validity out of finish signatures, including filtered lists."""

    def __init__(self, source, view):
        super().__init__(view)
        self.source_json = json.dumps(source, sort_keys=True).encode()
        self.view_signature = hashlib.sha256(json.dumps(view, sort_keys=True).encode()).hexdigest()


def sidecar_path(journal):
    return Path(journal).with_suffix(".time_validity_v2.json")


def observation_sha(entry):
    return hashlib.sha256(json.dumps(entry, sort_keys=True, separators=(",", ":"),
                                     allow_nan=True).encode()).hexdigest()


def _stat(path):
    value = Path(path).stat()
    return {name: getattr(value, "st_" + name) for name in
            ("dev", "ino", "size", "mtime_ns", "ctime_ns")}


def _source_token(path, recorded_name):
    value = Path(path).stat()
    return f"{recorded_name}:{value.st_size}:{value.st_mtime_ns}"


def _validate_upgrade(original, upgraded):
    if (not isinstance(original, dict) or type(original.get("schema", 1)) is not int
            or original.get("schema", 1) != 1
            or original.get("raw_signature_schema", "field-major-v1") != "field-major-v1"):
        raise ValueError("observation is not legacy field-major time-validity schema 1")
    if type(upgraded.get("schema")) is not int or upgraded.get("schema") != 2:
        raise ValueError("migration requires time-validity schema 2")
    for key in ("raw_hit_signature", "n_cmt", "n_events"):
        if not original.get("raw_hit_signature") or original[key] != upgraded[key]:
            raise ValueError(f"original ROOT disagrees with recorded {key}")
    # Preserve duplicates/order: a set comparison would reintroduce Issue 65.
    if original["nonfinite_keys"] != [[key[1], key[3]] for key in upgraded["nonfinite_keys"]]:
        raise ValueError("original ROOT disagrees with recorded non-finite hit sequence")
    if phc_quality.time_validity_reasons(upgraded, upgraded, exact=True):
        raise ValueError("invalid upgraded time-validity record")


def _load_rows(journal):
    # Match rounds.load_journal's refit/truncation behavior without loading proofs.
    rows = {}
    for line in Path(journal).read_text().splitlines():
        if line.strip():
            entry = json.loads(line)
            index = int(entry["round"])
            rows = {key: value for key, value in rows.items() if key < index}
            rows[index] = entry
    return [rows[key] for key in sorted(rows)]


def migrate(journal, round_i, root_path, *, write=False, step_size=16384):
    journal = Path(journal)
    entry = next((row for row in _load_rows(journal) if int(row["round"]) == int(round_i)), None)
    if entry is None:
        raise ValueError(f"round {round_i} absent from journal")
    token = entry.get("input_token")
    if not token:
        raise ValueError("original observation has no pinned ROOT input_token; preserve it and re-evaluate in a separate series")
    recorded_name = token.rsplit(":", 2)[0]
    supplied_path = Path(root_path)
    if qa_session.input_token(supplied_path) != token:
        raise ValueError("original ROOT token changed; supply the retained original attempt, never a later round ROOT")
    root_path = supplied_path.resolve(strict=True)
    if _source_token(root_path, recorded_name) != token:
        raise ValueError("original ROOT token changed; supply the retained original attempt, never a later round ROOT")
    context = entry.get("scoring_context") or {}
    if type(context.get("version")) is not int or context.get("version") not in (2, 3):
        raise ValueError("only PHC scoring versions 2/3 have time-validity records")
    detectors = context.get("required_detectors") or []
    if not detectors:
        raise ValueError("detector definition missing")
    original = {det: entry.get("per_det", {}).get(det, {}).get("time_validity") for det in detectors}
    if any(not isinstance(value, dict) or type(value.get("schema", 1)) is not int
           or value.get("schema", 1) != 1 for value in original.values()):
        raise ValueError("all requested detectors must have legacy time-validity observations")
    report = {"status": "would_scan_original_root", "round": int(round_i),
              "root_path": str(root_path), "input_token": token,
              "observation_sha256": observation_sha(entry),
              "sidecar": str(sidecar_path(journal))}
    if not write:
        return report
    before = _stat(root_path)
    with hodo_btof_monitor.uproot.open(root_path, array_cache=None) as root:
        particle = (context.get("input_selection") or {}).get("histograms", context["particle"])
        validity = hodo_btof_monitor._time_validity(root, detectors, particle,
                    include_energy=context["version"] == 3, step_size=step_size)
    for det in detectors:
        _validate_upgrade(original[det], validity.get(det) or {})
    digest = hashlib.sha256()
    with root_path.open("rb") as stream:
        while block := stream.read(1024 * 1024):
            digest.update(block)
    if _stat(root_path) != before or _source_token(root_path, recorded_name) != token:
        raise ValueError("original ROOT changed during migration; no proof written")
    # Do not upgrade a concurrently refitted or replaced journal observation.
    if not any(observation_sha(row) == report["observation_sha256"] for row in _load_rows(journal)):
        raise ValueError("journal observation changed during migration; no proof written")
    proof = {"observation_sha256": report["observation_sha256"], "input_token": token,
             "root_path": str(root_path), "root_stat": before,
             "root_sha256": digest.hexdigest(), "validity": validity}
    proof["proof_sha256"] = observation_sha(proof)
    from .calib_state_io import locked_path, write_json
    destination = sidecar_path(journal)
    with locked_path(destination):
        payload = json.loads(destination.read_text()) if destination.exists() else {"schema": 1, "observations": {}}
        if (not isinstance(payload, dict) or type(payload.get("schema")) is not int
                or payload.get("schema") != 1 or not isinstance(payload.get("observations"), dict)):
            raise ValueError("unsupported migration sidecar")
        payload["observations"][report["observation_sha256"]] = proof
        write_json(destination, payload)
    return dict(report, status="proof_written", root_sha256=digest.hexdigest())


def apply_migrations(journal, path):
    """Use matching sidecar proofs in memory; never rewrite saved observations."""
    destination = sidecar_path(path)
    if not destination.exists():
        return journal
    try:
        payload = json.loads(destination.read_text())
        if (not isinstance(payload, dict) or type(payload.get("schema")) is not int
                or payload.get("schema") != 1 or not isinstance(payload.get("observations"), dict)):
            raise ValueError("unsupported sidecar schema")
    except (OSError, ValueError, TypeError) as error:
        result = copy.deepcopy(journal)
        for entry in result:
            entry["_time_validity_migration_error"] = f"time-validity migration sidecar invalid: {error}"
        return [SourceBoundObservation(source, view) for source, view in zip(journal, result)]
    result = []
    for original in journal:
        proof = payload["observations"].get(observation_sha(original))
        entry = original
        if proof is not None:
            try:
                if not isinstance(proof, dict):
                    raise ValueError("invalid proof record")
                if proof.get("proof_sha256") != observation_sha({key: value for key, value in proof.items()
                                                               if key != "proof_sha256"}):
                    raise ValueError("proof checksum mismatch")
                if proof.get("observation_sha256") != observation_sha(original):
                    raise ValueError("observation hash mismatch")
                root = Path(proof["root_path"])
                if _stat(root) != proof["root_stat"]:
                    raise ValueError("retained original ROOT changed")
                token = original.get("input_token")
                if (not token or proof.get("input_token") != token
                        or _source_token(root, token.rsplit(":", 2)[0]) != token):
                    raise ValueError("original ROOT token mismatch")
                digest = proof["root_sha256"]
                if not isinstance(digest, str) or len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest):
                    raise ValueError("original ROOT content fingerprint missing")
                detectors = (original.get("scoring_context") or {})["required_detectors"]
                for det in detectors:
                    _validate_upgrade(original["per_det"][det]["time_validity"], proof["validity"][det])
                same_initial = (int(original["round"]) == 0
                                and original.get("input_integrity") == phc_quality.integrity_from_score(original))
                entry = copy.deepcopy(original)
                for det in detectors:
                    entry["per_det"][det]["time_validity"] = copy.deepcopy(proof["validity"][det])
                    if same_initial:
                        entry["input_integrity"]["per_det"][det]["time_validity"] = copy.deepcopy(proof["validity"][det])
            except (OSError, KeyError, TypeError, ValueError) as error:
                entry = copy.deepcopy(original)
                entry["_time_validity_migration_error"] = f"time-validity migration proof rejected: {error}; supply the original ROOT"
        result.append(SourceBoundObservation(original, entry) if entry is not original else entry)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("journal", type=Path)
    parser.add_argument("--round", required=True, type=int, dest="round_i")
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--write", action="store_true", help="scan original ROOT and write a sidecar proof")
    parser.add_argument("--step-size", type=int, default=16384)
    arguments = parser.parse_args()
    try:
        print(json.dumps(migrate(arguments.journal, arguments.round_i, arguments.root,
                                 write=arguments.write, step_size=arguments.step_size), sort_keys=True))
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(2, f"migration refused: {error}\n")


if __name__ == "__main__":
    main()
