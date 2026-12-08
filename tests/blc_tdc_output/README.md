# Compiled BLC TDC output regression

Build in a server-side case directory, with the output directory inside that
case. Example (replace CASE with the actual absolute case path):

```sh
cmake -S tests/blc_tdc_output -B CASE/build -DBLC_TDC_TEST_OUTPUT=CASE/artifacts -DCMAKE_BUILD_TYPE=RelWithDebInfo
cmake --build CASE/build --parallel 1
python tests/test_blc_tdc_output_safety.py --build-dir CASE/build -v
```

The fixture is compiled C++ and creates synthetic bcin/bcout TTrees and all
16 CTDC-vs-wire TH2s. Integer wire centres, a distinct wire16 population, and
dominant X/Y flow populations verify the half projections independently of fit
outcomes. Good, empty-half, empty-plane, and flat-plane cases exercise the
native ROOT/PDF/output metadata contract. Manual TSV tests check target scope
and exact applied-settings provenance. The saved input token must match the
fixture's resolved basename, size, and nanosecond modification time. Preview public CLI results are compared
to the production writer's selected half.

`blc_tdc_isolated` force-includes the generated paths override in both the
writer and common objects, so all test output stays below CASE/artifacts.
Only this isolated writer is executed by the tests. `BLC_TDC_candidate` and
`BLC_TDC_PREVIEW_candidate` use normal common objects without an override;
they are separate reviewed deployment artifacts, never installed by this
harness. `blc_tdc_header_sanity` compiles the public fit-options header alone.

No ROOT interpreter driver or macro, canonical bin output, parameter update,
calibration resume, or approval is part of this test.
