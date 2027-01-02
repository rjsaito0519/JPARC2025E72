import math
import sys
from pathlib import Path

import numpy as np
import uproot
from termcolor import colored

sys.path.append(str(Path(__file__).resolve().parents[2]))
from common.lib import fit_validity  # noqa: E402

detector_id_list = {
    "BLC1": 1,
    "BLC2": 1001,
}


class ResidualFitInvalid(ValueError):
    """Residual means/sigmas are not all finite or the reference plane is bad."""


# -- prepare residual correction data  -----------------------------------
def make_dictdata(root_file_path, input_path=None):
    """Build the established inclusive-Gaussian Ofs updates for one BLC.

    The native tree's ``ch`` branch, not incidental entry order, binds its eight
    planes. Both wire sides use the single BLCa/U1 plane-0 Gaussian center as
    reference. Thus that one reference Ofs receives exactly zero correction and
    the other 15 rows keep their explicit side/plane ID mapping.
    """
    try:
        with uproot.open(root_file_path) as file:
            if "tree" not in file:
                raise ResidualFitInvalid(f"{root_file_path}: residual fit tree is missing")
            tree = file["tree"].arrays(library="np")
    except ResidualFitInvalid:
        raise
    except Exception as error:
        raise ResidualFitInvalid(f"cannot open native residual fit {root_file_path}: {error}") from error

    if "BLC1_residual_" in str(root_file_path):
        detector_id = detector_id_list["BLC1"]
        detector_name = "BLC1"
    elif "BLC2_residual_" in str(root_file_path):
        detector_id = detector_id_list["BLC2"]
        detector_name = "BLC2"
    else:
        raise ResidualFitInvalid(f"cannot identify BLC1/BLC2 from residual fit path: {root_file_path}")

    required = ("ch", "residual_p0_val", "residual_p0_err", "residual_p1_val",
                "residual_fit_status")
    missing = [name for name in required if name not in tree]
    if missing:
        raise ResidualFitInvalid(f"{root_file_path}: missing native Gaussian branches {missing}")

    try:
        native_plane_ids = np.asarray(tree["ch"])
        if native_plane_ids.ndim != 1 or native_plane_ids.dtype.kind not in "iu":
            raise ValueError("native ch must be a one-dimensional integer branch")
        plane_ids = [int(value) for value in native_plane_ids]
    except (TypeError, ValueError, OverflowError) as error:
        raise ResidualFitInvalid(f"{root_file_path}: invalid native plane IDs: {error}") from error
    expected_planes = list(range(8))
    if len(plane_ids) != 8 or sorted(plane_ids) != expected_planes:
        raise ResidualFitInvalid(
            f"{root_file_path}: expected each native plane ID 0..7 exactly once; got {plane_ids}"
        )

    by_plane = {}
    for row_index, plane_id in enumerate(plane_ids):
        try:
            means = np.asarray(tree["residual_p0_val"][row_index], dtype=float)
            errors = np.asarray(tree["residual_p0_err"][row_index], dtype=float)
            widths = np.asarray(tree["residual_p1_val"][row_index], dtype=float)
            statuses = np.asarray(tree["residual_fit_status"][row_index])
        except (TypeError, ValueError, IndexError, OverflowError) as error:
            raise ResidualFitInvalid(
                f"{root_file_path}: invalid Gaussian result row for plane {plane_id}"
            ) from error
        if means.shape != (2,) or errors.shape != (2,) or widths.shape != (2,) or statuses.shape != (2,):
            raise ResidualFitInvalid(
                f"{root_file_path}: plane {plane_id} must have exactly a/b Gaussian results"
            )
        try:
            fit_ok = (statuses.dtype.kind in "iu" and
                      all(fit_validity.root_fit_status_ok(int(value)) for value in statuses))
        except (TypeError, ValueError, OverflowError):
            fit_ok = False
        if not fit_ok:
            raise ResidualFitInvalid(
                f"{root_file_path}: unusable native Gaussian fit status at plane {plane_id}: "
                f"{statuses.tolist()}"
            )
        if not fit_validity.all_finite(means.tolist() + errors.tolist() + widths.tolist()):
            raise ResidualFitInvalid(
                f"{root_file_path}: non-finite native Gaussian center/error/width at plane {plane_id}"
            )
        if any(error < 0.0 for error in errors) or any(width <= 0.0 for width in widths):
            raise ResidualFitInvalid(
                f"{root_file_path}: invalid native Gaussian error/width at plane {plane_id}"
            )
        by_plane[plane_id] = (means, widths)

    ranges = {}
    if input_path is not None:
        try:
            with uproot.open(input_path) as source:
                for plane in expected_planes:
                    for side in ("a", "b"):
                        suffix = "K" if Path(root_file_path).stem.endswith("_K") else "Pi"
                        name = f"{detector_name}{side}_Track_Residual_plane{plane}_{suffix}"
                        if name not in source:
                            raise KeyError(name)
                        edges = source[name].axis().edges()
                        ranges[(plane, side)] = (float(edges[0]), float(edges[-1]))
        except Exception as error:
            raise ResidualFitInvalid(
                f"cannot verify residual histogram bounds: {input_path}: {error}"
            ) from error

    reference = float(by_plane[0][0][0])  # BLCa/U1; fixed reference for all 16 rows.
    data = {}
    invalid = []
    for plane in expected_planes:
        means, widths = by_plane[plane]
        for side_index, side in enumerate(("a", "b")):
            row_id = detector_id + plane + (8 if side == "b" else 0)
            center, sigma = float(means[side_index]), float(widths[side_index])
            bounds = ranges.get((plane, side))
            if (bounds is not None and
                    (not bounds[0] <= center <= bounds[1] or sigma > bounds[1] - bounds[0])):
                invalid.append(str(row_id))
                continue
            correction = -(center - reference)
            if not math.isfinite(correction):
                invalid.append(str(row_id))
                continue
            data[str(row_id)] = [correction, sigma]

    expected_ids = {str(detector_id + offset) for offset in range(16)}
    if invalid or set(data) != expected_ids:
        raise ResidualFitInvalid(
            f"{root_file_path}: invalid or incomplete native Gaussian planes; "
            f"invalid={invalid}, missing={sorted(expected_ids - set(data))}, "
            f"extra={sorted(set(data) - expected_ids)}"
        )
    return data
