"""Private HTOF study. Times in ns, lengths in cm, momenta in GeV/c."""
from math import fsum, hypot, isfinite

C = 29.9792458
MASS = {211: 0.13957039, 321: 0.493677, 2212: 0.93827208816}


def positive(value):
    return value is not None and isfinite(value) and value > 0


def expected(points, pdg, length_cm, intervals):
    """Ordered (actual s_cm, p_gev) from one hypothesis and crossing."""
    mass = MASS[abs(pdg)]
    if (not positive(length_cm) or not 1 <= intervals <= 128
            or len(points) != intervals + 1):
        raise ValueError("incomplete path")
    weights = []
    for i, (s, p) in enumerate(points):
        if (not positive(p) or not isfinite(s) or abs(s - length_cm*i/intervals) > .001
                or (i and s <= points[i-1][0])):
            raise ValueError("invalid probe")
        weights.append(hypot(1, mass/p)/C)
    if points[0][0] != 0 or abs(points[-1][0] - length_cm) > 1e-8:
        raise ValueError("wrong endpoints")
    return fsum((b[0]-a[0])*(weights[i]+weights[i+1])/2
                for i, (a, b) in enumerate(zip(points, points[1:])))


def residual_shift(points, pdg, length_cm, intervals, helix_cm, helix_y0, gf_y0=None):
    """GenFit minus Helix in observed - expected, same measured time."""
    if not all(map(positive, (helix_cm, helix_y0))):
        raise ValueError("missing Helix reference")
    integral = expected(points, pdg, length_cm, intervals)
    mass = MASS[abs(pdg)]
    baseline = helix_cm*hypot(1, mass/helix_y0)/C
    length_only = length_cm*hypot(1, mass/helix_y0)/C
    vertex = length_cm*hypot(1, mass/points[0][1])/C
    y0 = length_cm*hypot(1, mass/gf_y0)/C if positive(gf_y0) else None
    return dict(integral=integral, total=baseline-integral, length=baseline-length_only,
                momentum_combined=length_only-vertex, transport=vertex-integral,
                same_plane=length_only-y0 if y0 is not None else None,
                reference=y0-vertex if y0 is not None else None)


def calibration_pairs(calibration_runs, evaluation_runs):
    """run_hodo htof order. Return basenames only, never invoke update_param."""
    cal, test = tuple(calibration_runs), tuple(evaluation_runs)
    if (not cal or not test or any(type(r) is not int or r <= 0 for r in cal+test)
            or len(set(cal+test)) != len(cal+test)):
        raise ValueError("require distinct calibration and evaluation runs")
    return [(f"run{r:05d}_Hodo.root", f"run{r:05d}_TPCHelixHTOF.root") for r in cal]


def pion_projection(row, path, intervals):
    """One flattened htof track and its keyed GenFit path. Never mutate baseline."""
    key = ("run_number", "event_number", "track", "cluster", "plane")
    if any(type(row.get(k)) is not int or row[k] < 0 or row[k] != path.get(k) for k in key):
        return "key_mismatch", None
    if abs(path.get("pdg", 0)) != 211 or path.get("material") is not True:
        return "wrong_hypothesis", None
    if row.get("pid") != 1 or row.get("is_beam") != 0 or row.get("is_accidental") != 0:
        return "tag", None
    if not positive(row.get("vertex_source")) or row.get("seg_match") != 1:
        return "unmatched", None
    seg = row.get("match_hit_seg")
    if (seg not in range(34) or any(d.get(k) != seg for d, k in
            ((row, "match_cl_seg"), (row, "extrap_seg"), (path, "segment")))):
        return "not_exact", None
    if not positive(row.get("t_sec")) or any(row.get(k) is None or not isfinite(row[k])
                                             for k in ("t_beam", "time0_seg_corr")):
        return "missing_time", None
    try:
        tof = expected(path["points"], path["pdg"], path["length_cm"], intervals)
    except (KeyError, TypeError, ValueError):
        return "missing_path", None
    p = path["points"][0][1]
    if p < .20:
        return "low_p", None
    return "ok", dict(p_vtx=p, dt_pi=row["t_sec"]-tof,
                      expectation=row["t_beam"]+tof+row["time0_seg_corr"])
