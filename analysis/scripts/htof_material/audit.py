"""Audit ProbeStream.hh CSV against a frozen manifest, without reading ROOT."""
import csv
from math import isfinite
from material import expected


def audit(stream, keys):
    """Keys are (run,event,entry,candidate,track,signed_pdg)."""
    groups = {}
    for key in keys:
        if key in groups:
            raise ValueError("duplicate manifest key")
        groups[key] = []
    if not groups:
        raise ValueError("empty manifest")
    for row in csv.reader(stream):
        if len(row) != 15:
            raise ValueError("bad probe width")
        key = (*map(int, row[:5]), int(row[8]))
        if key not in groups:
            raise ValueError("unlisted candidate")
        groups[key].append(row)
    results = {}
    for key, rows in groups.items():
        if not rows or any(row[:11] != rows[0][:11] for row in rows):
            raise ValueError("missing or inconsistent probe identity")
        head = rows[0]
        if head[10] in ("unselected", "probe_invalid", "probe_genfit_error"):
            if len(rows) != 1 or head[11:] != ["-1", "nan", "nan", "nan"]:
                raise ValueError("invalid sentinel")
            results[key] = dict(status=head[10])
            continue
        if head[10] != "sampled" or [int(r[11]) for r in rows] != list(range(33)):
            raise ValueError("incomplete, reordered or duplicate grid")
        cluster, plane, seg = map(int, head[5:8])
        if cluster < 0 or not 0 <= plane < 8 or not 0 <= seg < 34:
            raise ValueError("bad crossing")
        length = float(head[9])
        points = [(float(r[12]), float(r[13])) for r in rows]
        times = [float(r[14]) for r in rows]
        fine = expected(points, key[-1], length, 32)
        coarse = expected(points[::2], key[-1], length, 16)
        native = times[-1] if (times[0] == 0 and all(map(isfinite, times))
                               and all(a < b for a, b in zip(times, times[1:]))) else None
        results[key] = dict(status="sampled", cluster=cluster, plane=plane, segment=seg,
                            length_cm=length, points=points, tof32_ns=fine,
                            delta32_16_ns=fine-coarse, native_ns=native,
                            delta32_native_ns=None if native is None else fine-native)
    return results
