"""Median overview prepended to an otherwise unchanged DC residual QA book."""
import bisect
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

PLANE_NAMES = ("U1", "UP1", "V1", "VP1", "U2", "UP2", "V2", "VP2")
MEDIAN_TOLERANCE_UM = 5.0


#_____________________________________________________________________________
def binned_median(values, edges, underflow=0.0, overflow=0.0):
    """Interpolate the median in its bin, including flow counts in its rank."""
    counts = [float(v) for v in values]
    bounds = [float(v) for v in edges]
    tails = [float(underflow), float(overflow)]
    if len(bounds) != len(counts) + 1 or not counts:
        raise ValueError("invalid residual histogram shape")
    if not all(math.isfinite(v) for v in counts + bounds + tails):
        raise ValueError("nonfinite residual histogram")
    if any(v < 0 for v in counts + tails):
        raise ValueError("negative residual histogram counts")
    if any(b <= a for a, b in zip(bounds, bounds[1:])):
        raise ValueError("residual histogram edges are not increasing")
    total = sum(counts) + sum(tails)
    if total <= 0:
        return None
    rank = 0.5 * total - tails[0]
    if rank <= 0 or rank > sum(counts):
        return None
    cumulative = []
    running = 0.0
    for value in counts:
        running += value
        cumulative.append(running)
    index = bisect.bisect_left(cumulative, rank)
    before = cumulative[index - 1] if index else 0.0
    fraction = (rank - before) / counts[index]
    return bounds[index] + fraction * (bounds[index + 1] - bounds[index])


#_____________________________________________________________________________
def read_medians(root_path, *, run, blc, particle):
    import uproot

    if blc not in (1, 2) or particle not in ("Pi", "K"):
        raise ValueError("BLC1/BLC2 and Pi/K are required")
    records = []
    with uproot.open(root_path, handler=uproot.source.file.MemmapSource) as source:
        tree = source["bcin" if blc == 1 else "bcout"]
        if tree.num_entries:
            actual = tree["run_number"].array(entry_stop=1, library="np")
            if len(actual) != 1 or int(actual[0]) != int(run):
                raise ValueError("residual input belongs to a different run")
        for side in ("a", "b"):
            for plane, name in enumerate(PLANE_NAMES):
                key = f"BLC{blc}{side}_Track_Residual_plane{plane}_{particle}"
                histogram = source[key]
                counts, edges = histogram.to_numpy()
                flows = histogram.values(flow=True)
                median = binned_median(counts, edges, flows[0], flows[-1])
                total = float(sum(counts) + flows[0] + flows[-1])
                records.append({
                    "detector": f"BLC{blc}{side}", "plane": plane, "name": name,
                    "median_um": None if median is None else float(median * 1000.0),
                    "entries": total, "underflow": float(flows[0]),
                    "overflow": float(flows[-1]),
                    "invalid_reason": ("empty" if total == 0 else "median outside stored axis")
                                      if median is None else None,
                })
    return records


#_____________________________________________________________________________
def read_gaussian_centers(fit_root_path, input_root_path, *, run, blc, particle, expected_input_token):
    """Read the just-produced native BLC residual Gaussian centers for this exact input.

    The caller invokes this immediately after BLC_residual on input_root_path.
    Do not substitute histogram medians or refit another ROOT when the native
    fit result is missing, stale, malformed, or has an invalid fit status.
    """
    import numpy as np
    import uproot
    from . import fit_validity, input_check, qa_session

    fit_path, input_path = Path(fit_root_path), Path(input_root_path)
    if blc not in (1, 2) or particle not in ("Pi", "K"):
        raise ValueError("BLC1/BLC2 and Pi/K are required")
    expected_name = f"run{int(run):05d}_BLC{int(blc)}_residual_{particle}.root"
    if (fit_path.name != expected_name or fit_path.parent.name != f"run{int(run):05d}"):
        raise ValueError("native residual fit path run/particle/chamber does not match request")
    if not fit_path.is_file() or not input_path.is_file():
        raise ValueError("native Gaussian fit or bound residual input is missing")
    before_token = qa_session.input_token(input_path)
    if before_token != expected_input_token:
        raise ValueError("residual input changed after native fit started")
    if fit_path.stat().st_mtime_ns <= input_path.stat().st_mtime_ns:
        raise ValueError("native Gaussian fit is not newer than its residual input")
    input_check.require_run_chamber_identity(
        input_path, int(run), "BcIn" if blc == 1 else "BcOut",
    )
    with uproot.open(fit_path, handler=uproot.source.file.MemmapSource) as source:
        if "tree" not in source:
            raise ValueError("native residual fit tree is missing")
        tree = source["tree"]
        required = ("residual_p0_val", "residual_p0_err", "residual_p1_val", "residual_fit_status")
        if any(name not in tree for name in required) or tree.num_entries != 8:
            raise ValueError("native residual fit branches or eight plane rows are missing")
        means = np.stack(tree["residual_p0_val"].array(library="np").tolist()).astype(float)
        errors = np.stack(tree["residual_p0_err"].array(library="np").tolist()).astype(float)
        widths = np.stack(tree["residual_p1_val"].array(library="np").tolist()).astype(float)
        statuses = np.stack(tree["residual_fit_status"].array(library="np").tolist())
    if means.shape != (8, 2) or errors.shape != (8, 2) or widths.shape != (8, 2) or statuses.shape != (8, 2):
        raise ValueError("native residual fit does not contain all 16 plane-side results")
    if (not np.isfinite(means).all() or not np.isfinite(errors).all()
            or not np.isfinite(widths).all() or (errors < 0).any() or (widths <= 0).any()):
        raise ValueError("native residual Gaussian center, center error, or width is invalid")
    if not all(fit_validity.root_fit_status_ok(int(value)) for value in statuses.flat):
        raise ValueError("native residual Gaussian fit status is invalid")

    records = []
    with uproot.open(input_path, handler=uproot.source.file.MemmapSource) as source:
        for side_index, side in enumerate(("a", "b")):
            for plane, name in enumerate(PLANE_NAMES):
                hist_name = f"BLC{blc}{side}_Track_Residual_plane{plane}_{particle}"
                if hist_name not in source:
                    raise ValueError(f"bound residual histogram is missing: {hist_name}")
                edges = np.asarray(source[hist_name].axis().edges(), dtype=float)
                center, error = float(means[plane, side_index]), float(errors[plane, side_index])
                width = float(widths[plane, side_index])
                if (edges.ndim != 1 or len(edges) < 2 or not np.isfinite(edges).all()
                        or not edges[0] <= center <= edges[-1]
                        or width > edges[-1] - edges[0]):
                    raise ValueError(f"native residual Gaussian result is outside input bounds: {hist_name}")
                records.append({
                    "detector": f"BLC{blc}{side}", "side": side, "plane": plane, "name": name,
                    "gaussian_center_um": center * 1000.0,
                    "gaussian_center_error_um": error * 1000.0,
                    "gaussian_sigma_um": width * 1000.0,
                    "fit_status": int(statuses[plane, side_index]),
                    "input_histogram": hist_name,
                })
    if qa_session.input_token(input_path) != expected_input_token:
        raise ValueError("residual input changed while native fit values were being read")
    reference = means[0, 0]
    relative = [-(float(means[p, s]) - reference) * 1000.0
                for p in range(8) for s in range(2)]
    return {
        "records": records,
        "fit_root": str(fit_path),
        "fit_root_sha256": qa_session.file_sha256(fit_path, n=64),
        "input_root": str(input_path),
        "input_token": expected_input_token,
        "reference": "BLC%da/U1 native Gaussian center" % blc,
        "relative_corrections_um": relative,
        "max_abs_relative_correction_um": max(abs(value) for value in relative),
        "fit_definition": "ana_helper::residual_fit; two Gaussian fits, +/-1.3 RMS then +/-1.3 fitted sigma",
    }


#_____________________________________________________________________________
def outside_tolerance(value):
    """Treat only floating-point roundoff at the five-micrometre boundary as equal."""
    return abs(float(value)) > MEDIAN_TOLERANCE_UM and not math.isclose(
        abs(float(value)), MEDIAN_TOLERANCE_UM, rel_tol=0.0, abs_tol=1.e-9,
    )


#_____________________________________________________________________________
def median_block_reason(records, *, blc):
    """Require a measured median within tolerance for every plane of a chamber pair."""
    expected = {(f"BLC{blc}{side}", plane) for side in ("a", "b") for plane in range(8)}
    actual = {(row.get("detector"), row.get("plane")) for row in records}
    if len(records) != 16 or actual != expected:
        return f"residual_median_unavailable: BLC{blc} requires all 16 planes"
    missing = []
    outside = []
    for row in records:
        label = f"{row['detector']}/{row.get('name', row['plane'])}"
        value = row.get("median_um")
        if value is None or not math.isfinite(float(value)):
            missing.append(label)
        elif outside_tolerance(value):
            outside.append(f"{label}={float(value):+.2f}um")
    if missing:
        return "residual_median_unavailable: " + ", ".join(missing)
    if outside:
        return "residual_median_outside: " + ", ".join(outside) + "; tolerance=+/-5um"
    return ""


#_____________________________________________________________________________
def draw_summary(gaussian, medians, output_pdf, *, run, blc, particle):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    finite = [abs(row["gaussian_center_um"]) for row in gaussian["records"]]
    extent = max(7.5, 1.25 * max(finite, default=0.0))
    fig, axes = plt.subplots(2, 1, figsize=(12.5, 10), sharey=True)
    for side, ax in zip(("a", "b"), axes):
        rows = [row for row in gaussian["records"] if row["side"] == side]
        ax.axhline(0, color="#333333", linewidth=1.0, label="Absolute zero")
        for limit in (-MEDIAN_TOLERANCE_UM, MEDIAN_TOLERANCE_UM):
            ax.axhline(limit, color="#d55e00", linestyle="--", linewidth=1.5)
            ax.text(1.01, limit, f"{limit:+g} µm",
                    transform=ax.get_yaxis_transform(), color="#d55e00",
                    ha="left", va="bottom" if limit > 0 else "top",
                    fontsize=10, clip_on=False)
        ax.errorbar([row["plane"] for row in rows],
                    [row["gaussian_center_um"] for row in rows],
                    yerr=[row["gaussian_center_error_um"] for row in rows],
                    fmt="o", color="#3274a1", capsize=2, label="Native Gaussian peak center")
        for row in rows:
            ax.annotate(f"{row['gaussian_center_um']:+.2f}",
                        (row["plane"], row["gaussian_center_um"]),
                        textcoords="offset points", xytext=(0, 8 if row["gaussian_center_um"] >= 0 else -13),
                        ha="center", fontsize=9)
        ax.set_xticks(range(8), PLANE_NAMES)
        ax.set_xlim(-0.5, 7.5)
        ax.set_ylim(-extent, extent)
        ax.set_ylabel("Absolute Gaussian center [µm]")
        ax.set_xlabel("Plane")
        ax.grid(axis="y", alpha=0.2)
        ax.set_title(f"BLC{blc}{side}", loc="left", fontsize=13)

    reason = median_block_reason(medians, blc=blc)
    outside = [row for row in medians
               if row["median_um"] is not None and outside_tolerance(row["median_um"])]
    median_status = "within limits" if not reason else "review required"
    median_unavailable = sum(1 for row in medians if row["median_um"] is None)
    fig.suptitle(f"run{run:05d}  BLC{blc} residual Gaussian centers ({particle})",
                 y=0.965, fontsize=17)
    handles, labels = axes[0].get_legend_handles_labels()
    handles.append(plt.Line2D([], [], color="#d55e00", linestyle="--", linewidth=1.5))
    labels.append("Display reference ±5 µm (absolute peak position)")
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.95),
               ncol=3, frameon=False, fontsize=9)
    fig.text(0.05, 0.047,
             f"Relative convergence: max correction {gaussian['max_abs_relative_correction_um']:.3f} µm "
             f"from {gaussian['reference']} (DC ±5 µm criterion).",
             fontsize=8.5, wrap=True)
    fig.text(0.05, 0.019,
             f"Median safety guard: separate and unchanged; {median_status}, "
             f"{len(outside)}/16 outside, {median_unavailable}/16 unavailable.",
             fontsize=8.5, wrap=True)
    fig.tight_layout(rect=(0.02, 0.075, 0.99, 0.88))
    fig.savefig(output_pdf)
    plt.close(fig)


#_____________________________________________________________________________
def page_count(path):
    exe = shutil.which("pdfinfo")
    if not exe:
        raise RuntimeError("pdfinfo not available")
    result = subprocess.run([exe, str(path)], capture_output=True, text=True, timeout=30)
    match = re.search(r"^Pages:\s+(\d+)\s*$", result.stdout, re.M)
    if result.returncode or not match:
        raise RuntimeError(f"cannot read residual PDF: {Path(path).name}")
    return int(match.group(1))


#_____________________________________________________________________________
def prepend_summary(root_path, fit_root_path, source_pdf, *, run, blc, particle,
                    expected_input_token, output_pdf=None):
    """Prepend a Gaussian-center page and a separate median-guard reference to a fresh DC book."""
    source_pdf = Path(source_pdf)
    output_pdf = Path(output_pdf) if output_pdf is not None else source_pdf
    exe = shutil.which("pdfunite")
    if not exe:
        raise RuntimeError("pdfunite not available")
    old_pages = page_count(source_pdf)
    gaussian = read_gaussian_centers(
        fit_root_path, root_path, run=run, blc=blc, particle=particle,
        expected_input_token=expected_input_token,
    )
    medians = read_medians(root_path, run=run, blc=blc, particle=particle)
    output_pdf.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".dc-residual-qa-", dir=output_pdf.parent) as directory:
        directory = Path(directory)
        overview = directory / "overview.pdf"
        combined = directory / "combined.pdf"
        draw_summary(gaussian, medians, overview, run=run, blc=blc, particle=particle)
        result = subprocess.run([exe, str(overview), str(source_pdf), str(combined)],
                                capture_output=True, text=True, timeout=120)
        if result.returncode or page_count(combined) != old_pages + 1:
            raise RuntimeError("residual Gaussian QA prepend failed")
        os.replace(combined, output_pdf)
    return {"gaussian": gaussian, "medians": medians,
            "median_guard_reason": median_block_reason(medians, blc=blc),
            "median_tolerance_um": MEDIAN_TOLERANCE_UM,
            "pages_before": old_pages, "pages_after": old_pages + 1}
