"""Evaluate frozen independent tags. Scores are supplied by held-out models."""
from math import isfinite
from collections import Counter

SPECIES = (211, 321, 2212)


def assess(manifest, observations, calibration_runs):
    """Keys are (run,event,candidate). No filling missing hypotheses with zero."""
    rows = {}
    counts = Counter()
    for key, tag in manifest:
        if key in rows or key[0] in calibration_runs or tag not in SPECIES:
            raise ValueError("duplicate, calibration overlap or invalid tag")
        obs = observations.get(key, {})
        available = {}
        for source in ("dedx", "tof"):
            scores = obs.get(source) or {}
            if source == "tof" and obs.get("match") != "exact":
                continue
            if all(scores.get(h) is not None and isfinite(scores[h]) for h in SPECIES):
                available[source] = scores
        mode = "+".join(available) or "missing"
        # Joint model must be trained separately. Marginal scores can be correlated.
        model = obs.get("joint") if len(available) == 2 else available.get(mode)
        winner = None
        if model and all(model.get(h) is not None and isfinite(model[h]) for h in SPECIES):
            ranked = sorted(SPECIES, key=model.get, reverse=True)
            if model[ranked[0]] > model[ranked[1]]:
                winner = ranked[0]
        rows[key] = (tag, mode, winner, obs.get("match"), obs.get("reason"))
        counts[tag, mode, winner] += 1
    if observations.keys() - rows.keys():
        raise ValueError("outside frozen manifest")
    return rows, counts
