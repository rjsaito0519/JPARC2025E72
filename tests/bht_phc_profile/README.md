# BHT PHC profile regression

Requires CMake >=3.22, C++17, ROOT and the normal project dependencies.
Build outside the source tree; this does not replace any installed binary.

```sh
cmake -S tests/bht_phc_profile -B /private/task/build -DCMAKE_PREFIX_PATH=/path/to/root
cmake --build /private/task/build --parallel 1
ctest --test-dir /private/task/build --output-on-failure
```

The C++ test compares profile means, errors and effective entries to ROOT ProfileX for unweighted and weighted histograms. It tests varying bands, invalid bounds/counts, a known curved signal with background, background-only and low-statistics fallbacks, retention of an already aligned ridge, and saved ROOT diagnostics. Fixed random seeds make the signal test reproducible.

An optional frozen-data smoke needs Python NumPy/Uproot and a private input containing a hodo/run_number TTree plus all 63 U/D raw and corrected BHT histograms:

```sh
python tests/bht_phc_profile/check_frozen.py /private/task/build/bin/bht_profile_BHT_PHC /private/task/frozen.root /private/task/new_smoke_directory
```

The output directory must be new. The script runs isolated legacy/adaptive fits, checks the unchanged main tree schema, exact legacy fallback values, adaptive peak-gain/statistics conditions, All selection metadata and missing-histogram rejection without partial ROOT/PDF publication. It writes logs and report.json. No live parameters, decode, Slack or adoption state are touched.

Implementation validation on 2026-12-10 used the frozen raw BHT distributions from the run2274-2276 group (representative 2276), not a new decode. The compact smoke input's corrected CBTOF histograms were empty placeholders: those right-hand QA panels do not evaluate corrected BTOF. Never use this fixture for calibration adoption. The source raw histograms and extraction metadata are retained in the server study directory. Results: 38 of 126 sides selected curve bands; 88 retained the exact legacy result. This establishes fitter behavior, not a final combined BTOF improvement.

Final quality still comes from a real PHC round's re-decode and the existing BTOF/T1 adoption checks. The inner fixed-peak score is a selection guard, not an independent validation sample.
