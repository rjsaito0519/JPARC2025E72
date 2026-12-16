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
    with uproot.open(root_path) as source:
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
def draw_summary(records, output_pdf, *, run, blc, particle):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    finite = [abs(row["median_um"]) for row in records if row["median_um"] is not None]
    extent = max(1.5 * MEDIAN_TOLERANCE_UM, 1.35 * max(finite, default=0.0))
    fig, axes = plt.subplots(2, 1, figsize=(12.5, 10), sharey=True)
    for side, ax in zip(("a", "b"), axes):
        rows = [row for row in records if row["detector"] == f"BLC{blc}{side}"]
        ax.axhspan(-MEDIAN_TOLERANCE_UM, MEDIAN_TOLERANCE_UM,
                   color="#59a14f", alpha=0.12, label="Median QA reference: +/-5 um")
        ax.axhline(0, color="#333333", linewidth=1.0, label="Zero")
        for limit in (-MEDIAN_TOLERANCE_UM, MEDIAN_TOLERANCE_UM):
            ax.axhline(limit, color="#c44e52", linestyle="--", linewidth=1.1)
        valid = [row for row in rows if row["median_um"] is not None]
        outside = [row for row in valid if outside_tolerance(row["median_um"])]
        ax.scatter([r["plane"] for r in valid], [r["median_um"] for r in valid],
                   color="#3274a1", s=55, zorder=4, label="Median")
        ax.scatter([r["plane"] for r in outside], [r["median_um"] for r in outside],
                   color="#c44e52", s=60, zorder=5, label="Outside QA reference")
        for row in rows:
            value = row["median_um"]
            if value is None:
                ax.text(row["plane"], -0.88 * extent, row["invalid_reason"],
                        color="#777777", ha="center", fontsize=9, rotation=20)
            else:
                ax.annotate(f"{value:+.2f}", (row["plane"], value),
                            textcoords="offset points", xytext=(0, 9 if value >= 0 else -15),
                            ha="center", fontsize=10)
        ax.set_xticks(range(8), PLANE_NAMES)
        ax.set_xlim(-0.5, 7.5)
        ax.set_ylim(-extent, extent)
        ax.set_ylabel("Median residual [um]")
        ax.set_xlabel("Plane")
        ax.grid(axis="y", alpha=0.2)
        ax.set_title(f"BLC{blc}{side}: outside QA reference {len(outside)}/{len(valid)}"
                     + (f"; unavailable {8-len(valid)}" if len(valid) != 8 else ""),
                     loc="left", fontsize=13)
    fig.suptitle(f"run{run:05d}  BLC{blc} residual median overview ({particle})",
                 y=0.985, fontsize=18)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.95),
               ncol=4, frameon=False, fontsize=10)
    fig.text(0.05, 0.025,
             "Binned histogram medians; flow counts included in the rank. "
             "Dashed lines: median QA reference +/-5 um. Existing residual pages follow.",
             fontsize=9)
    fig.tight_layout(rect=(0.02, 0.045, 0.99, 0.89))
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
def prepend_summary(root_path, source_pdf, *, run, blc, particle, output_pdf=None):
    """Prepend one overview to a fresh native book; preserve all existing pages."""
    source_pdf = Path(source_pdf)
    output_pdf = Path(output_pdf) if output_pdf is not None else source_pdf
    exe = shutil.which("pdfunite")
    if not exe:
        raise RuntimeError("pdfunite not available")
    old_pages = page_count(source_pdf)
    records = read_medians(root_path, run=run, blc=blc, particle=particle)
    output_pdf.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".dc-median-", dir=output_pdf.parent) as directory:
        directory = Path(directory)
        overview = directory / "overview.pdf"
        combined = directory / "combined.pdf"
        draw_summary(records, overview, run=run, blc=blc, particle=particle)
        result = subprocess.run([exe, str(overview), str(source_pdf), str(combined)],
                                capture_output=True, text=True, timeout=120)
        if result.returncode or page_count(combined) != old_pages + 1:
            raise RuntimeError("residual median PDF prepend failed")
        os.replace(combined, output_pdf)
    return {"records": records, "median_tolerance_um": MEDIAN_TOLERANCE_UM,
            "pages_before": old_pages, "pages_after": old_pages + 1}
