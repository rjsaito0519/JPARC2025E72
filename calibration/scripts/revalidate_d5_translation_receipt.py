"""Revalidate only the existing D5 translation receipt for run 3019 after tool drift."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO), str(REPO / "calibration/scripts")]
import refine_d5_translation as translation
from common.lib import d5_alignment_proof

EXPECTED_CURRENT_ALGORITHM = "8d6b97614dc7d7aaf5f9d576d532cf4293188ea9b0c98531cffa206c021e0392"
EXPECTED_INTERMEDIATE_ALGORITHM = "c1eaced4e2d1f07e2e7edcfcd9112366f4fe458681348df57124c07224af20ca"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def write_atomic(path, data):
    path = Path(path)
    staged = path.with_name(path.name + ".revalidation.tmp")
    staged.write_bytes(data)
    staged.replace(path)


def same_except_hashes(old, current):
    left = json.loads(json.dumps(old))
    right = json.loads(json.dumps(current))
    for value in (left, right):
        value.pop("algorithm", None)
        value.pop("metric_tool", None)
    return left == right


def revalidate(run, particle, history_dir, output_dir):
    if run != 3019 or particle != "K":
        raise ValueError("this revalidation is restricted to run 3019 kaons")
    history_dir = Path(history_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    originals = history_dir / "native_revalidation_v2"
    original_receipt = originals / "original_d5_translation_receipt.json"
    original_marker = originals / "original_d5_converged.json"
    if not original_receipt.is_file() or not original_marker.is_file():
        raise ValueError("verified original receipt and marker backups are missing")

    receipt_path = translation.evidence_path(run, particle)
    marker_path = d5_alignment_proof.position_evidence_path(run).parent / "d5_converged.txt"
    before_receipt = receipt_path.read_bytes()
    before_marker = marker_path.read_bytes()
    live = json.loads(before_receipt)
    marker_live = json.loads(before_marker)
    if live.get("identity", {}).get("algorithm") != EXPECTED_INTERMEDIATE_ALGORITHM:
        raise ValueError("canonical receipt is not the expected interrupted 3019 intermediate")
    if not live.get("revalidation"):
        raise ValueError("intermediate receipt lacks its recorded revalidation")
    if marker_live.get("translation_receipt_sha256") != sha(before_receipt):
        raise ValueError("current marker does not bind the interrupted intermediate receipt")

    old_bytes = original_receipt.read_bytes()
    old_marker_bytes = original_marker.read_bytes()
    old = json.loads(old_bytes)
    old_marker = json.loads(old_marker_bytes)
    current = translation.source_context(run, particle)["identity"]
    if current.get("algorithm") != EXPECTED_CURRENT_ALGORITHM:
        raise ValueError("refine_d5_translation.py does not have its confirmed starting digest")
    if not same_except_hashes(old["identity"], current):
        raise ValueError("scientific inputs or response helper differ from the original receipt")
    if old_marker.get("translation_receipt_sha256") != sha(old_bytes):
        raise ValueError("saved original marker does not bind the saved original receipt")
    if old_marker.get("translation_artifacts") != old.get("artifacts"):
        raise ValueError("saved original marker artifact binding differs")
    manifest = translation.read(Path(old["work"]) / "manifest.json")
    if manifest.get("identity") != old["identity"]:
        raise ValueError("saved manifest does not match the original receipt")
    if not old.get("artifacts") or any(
        translation.digest(path) != value for path, value in old["artifacts"].items()
    ):
        raise ValueError("one or more original sealed artifacts changed")

    roots = {Path(path).name: Path(path) for path in old["artifacts"] if str(path).endswith(".root")}
    names = {
        "baseline": f"run{run:05d}_D5_{particle}.root",
        "probe0": f"run{run:05d}_D5_{particle}_probe0.root",
        "probe_minus": f"run{run:05d}_D5_{particle}_probe_minus.root",
        "probe_plus": f"run{run:05d}_D5_{particle}_probe_plus.root",
    }
    if set(roots) != set(names.values()):
        raise ValueError("the sealed ROOT set differs from the expected 3019 four-file set")
    for label, name in names.items():
        translation.root_scope(roots[name], run, old["probe_events"] if label != "baseline" else None)

    old_metric_names = {
        "baseline": "baseline_full",
        "probe0": "probe0",
        "probe_minus": "probe_minus",
        "probe_plus": "probe_plus",
    }
    fresh = {}
    metric_details = []
    for label, name in names.items():
        rows = translation.metrics(roots[name], particle, output_dir, label + "_current")
        previous = translation.read(Path(old["work"]) / (old_metric_names[label] + ".metrics.json"))
        if rows != previous or len(rows) != 96:
            raise ValueError(f"current metrics differ from the original 96 centers: {label}")
        fresh[label] = rows
        for suffix in ("_current.metrics.log", "_current.metrics.json"):
            generated = output_dir / (label + suffix)
            metric_details.append({
                "label": label,
                "file": str(generated.resolve()),
                "sha256": translation.digest(generated),
                "rows": 96,
                "identical_to_original": True,
            })
    response = translation.solve_s(
        fresh["probe0"], fresh["probe_minus"], fresh["probe_plus"],
        step_um=old["response"]["step_um"],
        current_s_um=old["response"]["budget_s_before_um"],
    )
    if response != old["response"] or response["predicted_benefit"] is not False:
        raise ValueError("the current response calculation differs from the saved neutral result")
    if translation.source_context(run, particle)["identity"] != current:
        raise ValueError("active inputs changed during revalidation")

    backup_receipt = output_dir / "before_8d6_canonical_receipt.json"
    backup_marker = output_dir / "before_8d6_canonical_marker.json"
    if backup_receipt.exists() or backup_marker.exists():
        raise ValueError("before-image backups already exist")
    backup_receipt.write_bytes(before_receipt)
    backup_marker.write_bytes(before_marker)

    updated = json.loads(old_bytes)
    updated["identity"] = current
    for row in metric_details:
        updated["artifacts"][row["file"]] = row["sha256"]
    updated["revalidation"] = {
        "kind": "recomputed_existing_native_metrics",
        "original_receipt_sha256": sha(old_bytes),
        "intermediate_receipt_sha256": sha(before_receipt),
        "intermediate_algorithm_sha256": EXPECTED_INTERMEDIATE_ALGORITHM,
        "original_identity": old["identity"],
        "current_identity": current,
        "native_decode_repeated": False,
        "geometry_applied": False,
        "response_recomputed": True,
        "response_identical": True,
        "metrics": metric_details,
        "verified_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    if not translation.validate_current_receipt(run, particle, updated):
        raise ValueError("updated receipt failed current validation before write")

    marker_data = json.loads(old_marker_bytes)
    marker_data["translation_receipt_sha256"] = sha(
        (json.dumps(updated, indent=2, allow_nan=False) + "\n").encode()
    )
    marker_data["translation_artifacts"] = updated["artifacts"]
    new_receipt_bytes = (json.dumps(updated, indent=2, allow_nan=False) + "\n").encode()
    new_marker_bytes = (json.dumps(marker_data, sort_keys=True, allow_nan=False) + "\n").encode()
    if receipt_path.read_bytes() != before_receipt or marker_path.read_bytes() != before_marker:
        raise ValueError("canonical receipt or marker changed during revalidation")
    try:
        write_atomic(receipt_path, new_receipt_bytes)
        write_atomic(marker_path, new_marker_bytes)
        if not translation.validate_current_receipt(run, particle, translation.read(receipt_path)):
            raise ValueError("canonical receipt failed current validation")
        if not d5_alignment_proof.valid(run, particle):
            raise ValueError("canonical D5 marker proof failed current validation")
    except BaseException:
        if receipt_path.read_bytes() == new_receipt_bytes:
            write_atomic(receipt_path, before_receipt)
        if marker_path.read_bytes() == new_marker_bytes:
            write_atomic(marker_path, before_marker)
        raise
    return {
        "run": run,
        "particle": particle,
        "receipt": str(receipt_path),
        "marker": str(marker_path),
        "before_receipt": str(backup_receipt),
        "before_marker": str(backup_marker),
        "revalidation_work": str(output_dir),
        "state": updated["state"],
        "applied": updated["applied"],
        "metrics_identical": True,
        "position_proof_valid": True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=int)
    parser.add_argument("--kaon", action="store_true")
    parser.add_argument("--history-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(revalidate(args.run, "K" if args.kaon else "Pi",
                                args.history_dir, args.output_dir), sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
