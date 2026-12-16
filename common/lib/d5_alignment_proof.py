"""Read-only validation of the final, mutually consistent D5/DC solution."""
import json
from pathlib import Path

from . import config, dc_residual_summary, dcgeo_scope, input_check


def root_paths(run, particle):
    tag = f"run{int(run):05d}"
    decoded = Path(config.DECODE_DIR) / tag
    return {
        "d5": decoded / f"{tag}_D5_{particle}.root",
        "reference": Path(config.SCRATCH_DIR) / tag / f"{tag}_D5_{particle}_bc1reso.root",
        "bcin": decoded / f"{tag}_BcIn_resi_{particle}.root",
        "bcout": decoded / f"{tag}_BcOut_resi_{particle}.root",
    }


def snapshot(geometry, roots, particle):
    """Keep the schema-3 decode token format used by the alignment driver."""
    tokens = {}
    for key, path in roots.items():
        path = Path(path)
        stat = path.stat()
        tokens[key] = f"{path.name}:{stat.st_size}:{stat.st_mtime_ns}"
    return {"particle": particle, "geometry": dcgeo_scope.snapshot(geometry), "roots": tokens}


def valid(run, particle, *, marker_path=None, current=None, roots=None, automatic=False):
    """Require a current strict or manual-QA proof; stale inputs fail closed."""
    try:
        tag = f"run{int(run):05d}"
        marker = (Path(marker_path) if marker_path is not None else
                  Path(config.OUTPUT_DIR) / "calib" / tag / "d5_converged.txt")
        payload = json.loads(marker.read_text(encoding="utf-8"))
        if (not isinstance(payload, dict) or payload.get("schema") not in (3, 4)
                or payload.get("bcin_verified") is not True
                or payload.get("median_checked") is not True
                or payload.get("median_tolerance_um") != dc_residual_summary.MEDIAN_TOLERANCE_UM):
            return False
        if payload["schema"] == 4:
            reason = payload.get("median_review_reason")
            review = payload.get("manual_review_required")
            if (payload.get("median_policy") != "manual_qa"
                    or not isinstance(reason, str)
                    or type(review) is not bool or review != bool(reason)):
                return False
            if reason and (not reason.startswith("residual_median_outside:")
                           or not reason.partition(":")[2].strip()
                           or "residual_median_unavailable:" in reason):
                return False
            if automatic and review:
                return False
        roots = root_paths(run, particle) if roots is None else roots
        if current is None:
            geometry = (Path(config.PARAM_DIR) / "DCGEO" / config.SUB_DIR
                        / f"DCGeomParam_{tag}_{particle}")
            current = snapshot(geometry, roots, particle)
        if any(payload.get(key) != value for key, value in current.items()):
            return False
        for key in ("d5", "bcin", "bcout"):
            keys = (input_check.D5_TRACKING_PARAM_KEYS if key == "d5"
                    else input_check.BC_TRACKING_PARAM_KEYS)
            # Chamber fingerprints, rather than unrelated geometry rows, bind DCGEO.
            if input_check.stale_params(
                roots[key], particle, keys=tuple(key for key in keys if key != "DCGEO"),
                require_context=True,
            ):
                return False
        return True
    except (OSError, ValueError, KeyError, TypeError):
        return False
