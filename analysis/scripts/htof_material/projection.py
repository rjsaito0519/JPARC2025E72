"""Build private timing vectors. Original ADC, beam masks and tags stay intact."""
from math import nan
from pathlib import Path

from material import calibration_pairs, pion_projection


def preflight(directory, calibration_runs, evaluation_runs):
    pairs = calibration_pairs(calibration_runs, evaluation_runs)
    inputs = []
    for names in pairs:
        hodo, dst = (Path(directory)/name for name in names)
        if any(not f.is_file() or not f.stat().st_size for f in (hodo, dst)):
            raise ValueError("missing or empty input")
        if dst.stat().st_mtime_ns < hodo.stat().st_mtime_ns:
            raise ValueError("stale DST")
        inputs.extend((hodo, dst))
    return inputs


def project_event(event, clusters, paths, calibration_runs, evaluation_runs, intervals):
    """clusters and paths indexed by DST track ordinal, from independent records."""
    calibration_pairs(calibration_runs, evaluation_runs)
    run = event["run_number"]
    if run not in calibration_runs:
        raise ValueError("outside calibration split")
    n = len(event["pid"])
    branches = ("pid", "seg_match", "vertex_source", "extrap_seg", "extrap_plane",
                "match_cl_seg", "match_raw_seg", "match_hit_seg", "htof_adc_u",
                "htof_adc_d", "htof_adc_s", "is_beam", "is_accidental", "t_beam",
                "t_sec", "dt_pi", "p_vtx")
    if any(len(event[b]) != n for b in branches):
        raise ValueError("unaligned track vectors")
    dst = dict(event, dt_pi=[nan]*n, p_vtx=[nan]*n)
    status = []
    seen = set()
    for i in range(n):
        row = {b: event[b][i] for b in branches}
        row.update(run_number=run, event_number=event["event_number"], track=i,
                   time0_seg_corr=event["time0_seg_corr"], cluster=clusters.get(i),
                   plane=row["extrap_plane"])
        if i not in paths:
            status.append("missing_path")
            continue
        reason, result = pion_projection(row, paths[i], intervals)
        if result:
            seg = row["match_hit_seg"]
            if seg in seen:
                reason = "duplicate_hit_segment"
            else:
                seen.add(seg)
                for b in ("dt_pi", "p_vtx"):
                    dst[b][i] = result[b]
        status.append(reason)
    return dst, status
