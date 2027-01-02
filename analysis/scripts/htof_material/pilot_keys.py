"""Dry selection for transport diagnostics only. Never a PID validation tag."""
import csv
from hashlib import sha256
import json
from math import isfinite
from check_driver import SOURCE

BASE = SOURCE.parents[2]
MOD12 = BASE/"run03774_mod12_scale_scan_20261218/candidate_manifest.json"
EXCLUDE = (
    BASE/"run03774_center_match_current_gdml_20261222/fixed416_manifest.csv",
    BASE/"run03774_realdata_proton_pilot_20261226/fixed_proton_pilot30_manifest.csv",
    BASE/"run03774_independent_pair96_20261227/fixed_pair96_manifest.csv",
    BASE/"run03774_genfit_direction_repro30_20261220/fixed_candidates.tsv",
)


def pick():
    data = MOD12.read_bytes()
    if sha256(data).hexdigest() != "2157710da84f3dff8b30aaf94cbc797add3de583640ec41376b17d9e52deee06":
        raise ValueError("mod12 changed")
    source = json.loads(data)
    rows = source["rows"]
    excluded = set()
    for path in EXCLUDE:
        with path.open() as f:
            table = csv.DictReader(f, delimiter="\t" if path.suffix == ".tsv" else ",")
            excluded.update((int(r["run"]), int(r["event"])) for r in table)
    fields = ("run", "event", "source_entry", "candidate_index", "proton_track",
              "pion_track", "baseline_mass_GeV", "close_distance_mm",
              "lambda_vertex_x_mm", "lambda_vertex_y_mm", "lambda_vertex_z_mm")
    if any(len(rows[k]) != 5501 for k in fields):
        raise ValueError("unaligned columns")
    pools = {"central": [], "sideband": []}
    for row in zip(*(rows[k] for k in fields)):
        if row[:2] in excluded or row[0] != 3774 or not all(map(isfinite, row)):
            continue
        if not 0 <= row[7] < 5 or min(row[:6]) < 0 or row[4] == row[5]:
            continue
        delta = abs(row[6]*1000-1115.683)
        group = "central" if delta <= 8 else "sideband" if 12 <= delta <= 24 else None
        if group:
            digest = sha256(("transport-v1|"+"|".join(map(str, row[:6]))).encode()).digest()
            pools[group].append((digest, row))
    chosen = []
    used = set()
    for group, limit in (("sideband", 2), ("central", 6)):
        for _, row in sorted(pools[group]):
            if row[:2] in used:
                continue
            chosen.append((group, *row))
            used.add(row[:2])
            limit -= 1
            if not limit:
                break
        if limit:
            raise ValueError("insufficient events")
    if used & excluded or len(used) != 8:
        raise ValueError("event leakage")
    return sorted(chosen, key=lambda r: r[3])


if __name__ == "__main__":
    rows = pick()
    payload = json.dumps(rows, separators=(",", ":"), allow_nan=False).encode()
    print("events", len(rows), "central", sum(r[0]=="central" for r in rows),
          "ordered JSON rows SHA256", sha256(payload).hexdigest())
