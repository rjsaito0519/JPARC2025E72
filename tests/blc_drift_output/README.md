# BLC drift half integration tests

Configure this directory with CMake and BLC_DRIFT_TEST_OUTPUT pointing into a private case directory. The isolated executable redirects all QA and parameter output there; BLC_DRFT_candidate keeps the normal production paths and must not be used as the test executable.

Run tests/test_blc_drift_half_safety.py --build-dir <build>. The tests check wire16 separation, same-plane opposite-half borrowing, and rejection without parameter writes for empty or invalid inputs. They also inject an UPDATE failure and a mid-write failure in the isolated executable and verify that the original ROOT stays byte-identical. `BLC_DRIFT_TEST_FAIL_UPDATE` and `BLC_DRIFT_TEST_FAIL_WRITE_AFTER` are compiled only into `blc_drift_isolated`; the candidate/production build has no failure hooks.
