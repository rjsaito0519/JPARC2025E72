#!/usr/bin/env python3
"""Compare isolated legacy/adaptive BHT outputs and exercise All/error paths.

Arguments: compiled BHT_PHC, frozen input ROOT, new private output directory.
The input needs a hodo/run_number TTree and all raw/corrected BHT histograms.
No decode, live parameters, adoption or Slack operations are performed.
"""
import argparse
import collections
import json
import os
from pathlib import Path
import subprocess

import numpy as np
import uproot


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    args.binary = args.binary.resolve()
    env = dict(os.environ)
    env.pop("E72_CALIB_OUTPUT_RUN", None)
    env.pop("E72_CALIB_HIST_SELECTION", None)
    env.pop("E72_CALIB_PHC_TIME_WINDOW", None)
    with uproot.open(args.input) as source:
        run = int(source["hodo"]["run_number"].array(library="np")[0])
    name = f"run{run:05d}_BHT_PHC_K.root"

    def invoke(label, input_path, extra=(), selection=None, expected=0):
        output = args.output / label
        child_env = dict(env)
        if selection:
            child_env.update(E72_CALIB_HIST_SELECTION=selection,
                             E72_CALIB_PHC_TIME_WINDOW="-4 2")
        command = [str(args.binary), str(input_path), "K",
                   "--output-base", str(output), *extra]
        with (args.output / (label + ".log")).open("w") as log:
            result = subprocess.run(command, env=child_env, stdout=log,
                                    stderr=subprocess.STDOUT, timeout=180)
        assert result.returncode == expected, (label, result.returncode)
        return output / "root" / f"run{run:05d}" / name

    old_path = invoke("legacy", args.input, ["--legacy-profile"])
    new_path = invoke("adaptive", args.input)
    with uproot.open(old_path) as old, uproot.open(new_path) as new:
        assert old["tree"].typenames() == new["tree"].typenames()
        assert new["tree"].num_entries == 63
        a, b = (r["tree"].arrays(library="ak") for r in (old, new))
        d = new["profile_diagnostics"].arrays(library="np")
        assert len(d["ch"]) == 126
        for i in range(126):
            ch, side = int(d["ch"][i]), int(d["side"][i])
            if d["method"][i] == "fixed":
                for branch in old["tree"].keys():
                    left, right = a[branch][ch], b[branch][ch]
                    if branch != "ch":
                        left, right = left[side], right[side]
                    np.testing.assert_equal(float(left), float(right))
            else:
                gain = d["initial_peak_rms"][i] - d["selected_peak_rms"][i]
                assert gain >= max(.01, .05*d["initial_peak_rms"][i])
                assert d["coverage"][i] >= .8
                assert float(b["fit_status"][ch][side]) == 0
                assert float(b["n_fit"][ch][side]) >= 300
                assert 1 <= d["selected_iteration"][i] <= d["iterations_tried"][i] <= 5
                hist = f"BHT_seg{ch}{'UD'[side]}_BTOF_vs_DeltaE_K"
                assert "band_lower_" + hist in new
                assert "band_upper_" + hist in new
        report = {
            "methods": dict(collections.Counter(d["method"])),
            "reasons": dict(collections.Counter(d["reason"])),
            "examples": [
                {key: d[key][i].item() if isinstance(d[key][i], np.generic) else d[key][i]
                 for key in ("ch", "side", "method", "initial_peak_rms",
                             "selected_peak_rms", "selected_iteration", "coverage")}
                for i in range(126) if (int(d["ch"][i]),int(d["side"][i])) in
                {(15,1),(16,0),(17,1)}
            ],
            "fallback_exactly_matches_legacy": True,
        }

    all_input = args.output / "all_input.root"
    missing_input = args.output / "missing_input.root"
    with uproot.open(args.input) as source:
        for target, omit in ((all_input, False), (missing_input, True)):
            with uproot.recreate(target) as dest:
                dest.mktree("hodo", {"run_number": "uint32"})
                dest["hodo"].extend({"run_number": np.array([run], dtype="u4")})
                for key in source.keys(cycle=False):
                    if not key.startswith("BHT_"):
                        continue
                    if omit and key == "BHT_seg0U_BTOF_vs_DeltaE_K":
                        continue
                    dest[key[:-2] if not omit and key.endswith("_K") else key] = source[key]
    all_path = invoke("all", all_input, selection="All")
    with uproot.open(all_path) as result:
        assert str(result["calib_input_selection"]) == "All"
        assert str(result["calib_parameter_particle"]) == "K"
        assert result["tree"].num_entries == 63
    missing_path = invoke("missing", missing_input, expected=1)
    assert not missing_path.exists(), "do not publish a partial PHC ROOT"
    assert not list((args.output / "missing").rglob("*.pdf"))
    report["all_selection_and_missing_input"] = "passed"
    (args.output / "report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(report, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
