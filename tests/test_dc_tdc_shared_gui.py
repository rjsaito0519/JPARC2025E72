"""The production DC portal uses Hodo's shared GUI and native DC safety gates."""
import copy
import json
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np
import uproot

import test_dc_tdc_web as fixtures
from calibration.dc_tdc_web import gui, backend
from calibration.mip_web import mip_web
from common.lib import dc_tdc_tuning as tuning


class SharedDcTdcGuiTests(unittest.TestCase):
    portal_class = mip_web.Portal
    setUp = fixtures.DcTdcWebTests.setUp
    write = fixtures.DcTdcWebTests.write
    make_result = fixtures.DcTdcWebTests.make_result
    request = fixtures.DcTdcWebTests.request

    def state(self):
        code, state = self.request("/state")
        self.assertEqual(code, 200, state)
        return state

    def edit(self, key="BLC1a-0-lo"):
        state = self.state()
        code, edit = self.request("/edit", {"fingerprint": state["fingerprint"], "key": key})
        self.assertEqual(code, 200, edit)
        return edit

    def stage_fit(self, key="BLC1a-0-lo", amplitude=55.):
        edit = self.edit(key)
        settings = {**copy.deepcopy(self.settings), "function": "erfc", "range_mode": "fixed"}
        settings["parameters"][0] = amplitude
        with patch.object(self.app.native, "execute_preview", return_value=copy.deepcopy(self.good)):
            code, fit = self.request("/fit", {"fingerprint": edit["fingerprint"], "key": key,
                                             "settings": settings})
        self.assertEqual(code, 200, fit)
        self.assertTrue(fit["success"])
        self.assertIn("receipt", fit)
        code, staged = self.request("/stage", {"fingerprint": edit["fingerprint"], "key": key,
                                               "receipt": fit["receipt"]})
        self.assertEqual(code, 200, staged)
        return staged

    def review(self):
        state = self.state()
        code, review = self.request("/review", {"fingerprint": state["fingerprint"]})
        self.assertEqual(code, 200, review)
        return review

    def commit(self, review):
        return self.request("/write", {"fingerprint": review["fingerprint"],
                                       "revision": review["revision"],
                                       "hold_id": review["gate"]["hold_id"]})

    def test_same_html_and_navigation_framework_as_hodo(self):
        self.assertIsInstance(self.app, gui.App)
        code, page = self.request("/")
        self.assertEqual(code, 200)
        for marker in ('id="grid"', 'id="confirmation"', 'id="slider-scale"', 'id="plot-action"'):
            self.assertIn(marker, page)
        self.assertIn("右ドラッグ", page)
        self.assertIn('value="erfc"', page)
        state = self.state()
        self.assertEqual(state["detector"], "BLC1")
        self.assertEqual(state["page_size"], 16)
        self.assertEqual(state["allowed_functions"], ["erfc"])
        with patch.object(self.app.native, "execute_preview", side_effect=AssertionError("no fit on overview")):
            code, overview = self.request("/overview", {"fingerprint": state["fingerprint"], "page": 0})
        self.assertEqual(code, 200, overview)
        self.assertEqual(len(overview["channels"]), 16)
        self.assertEqual(overview["pages"], 2)
        self.assertEqual(overview["channels"][0]["label"], "BLC1a plane0 wire 0–15")
        query = {"run": ["12"], "particle": ["K"], "mode": ["dc_tdc"],
                 "detector": ["BLC1b"], "lane": ["bcin"]}
        self.assertIs(self.portal.resolve(query), self.app)

    def test_staging_is_not_write_and_batch_write_retries_exactly_one_lane(self):
        self.stage_fit()
        self.stage_fit("BLC1b-1-hi", 60.)
        self.assertEqual(tuning.load(12, "K")["rows"], {})
        review = self.review()
        self.assertEqual(len(review["rows"]), 2)
        self.assertTrue(all(row["changes"] for row in review["rows"]))
        with patch("common.lib.calib_ops.run_dispatch", return_value=(True, "queued")) as retry:
            code, saved = self.commit(review)
        self.assertEqual(code, 200, saved)
        self.assertEqual(saved["job"]["status"], "running")
        retry.assert_called_once()
        self.assertEqual(retry.call_args.kwargs["lane"], "bcin")
        self.assertEqual(retry.call_args.kwargs["hold_id"], "hold-bcin")
        rows = tuning.load(12, "K")["rows"]
        self.assertEqual(set(rows), {"BLC1a_CTDC_plane0_lo_K", "BLC1b_CTDC_plane1_hi_K"})
        self.assertEqual(rows["BLC1a_CTDC_plane0_lo_K"]["settings"]["parameters"][0], 55.)
        with patch("common.lib.calib_ops.run_dispatch") as duplicate:
            code, error = self.commit(review)
        self.assertEqual(code, 409)
        duplicate.assert_not_called()

    def test_other_lane_preview_survives_write_and_retry(self):
        other = self.portal.resolve({"run": ["12"], "particle": ["K"], "mode": ["dc_tdc"],
                                     "detector": ["BLC2"], "lane": ["bcout"]})
        state = other.state()
        settings = {**copy.deepcopy(self.settings), "function": "erfc", "range_mode": "fixed"}
        request = {"fingerprint": state["fingerprint"], "key": "BLC2a-0-lo", "settings": settings}
        with patch.object(other.native, "execute_preview", return_value=copy.deepcopy(self.good)):
            result = other.fit(request)
        other.stage({**request, "receipt": result["receipt"]})
        previous = other.review({"fingerprint": other.state()["fingerprint"]})
        self.stage_fit()
        with patch("common.lib.calib_ops.run_dispatch", return_value=(True, "queued")):
            self.assertEqual(self.commit(self.review())[0], 200)
        current = other.state()
        self.assertEqual(current["fingerprint"], previous["fingerprint"])
        self.assertIn("BLC2a-0-lo", current["staged"])
        with patch("common.lib.calib_ops.run_dispatch", return_value=(True, "queued")) as retry:
            saved = other.write({"fingerprint": previous["fingerprint"],
                                 "revision": previous["revision"],
                                 "hold_id": previous["gate"]["hold_id"]})
        self.assertEqual(saved["job"]["status"], "running")
        self.assertEqual(retry.call_args.kwargs["lane"], "bcout")

    def test_invalid_preview_in_batch_saves_nothing(self):
        self.stage_fit()
        self.stage_fit("BLC1b-1-hi")
        review = self.review()
        session = backend.read(self.app.native.staging_path)
        token = next(token for token, row in session["receipts"].items() if row["key"] == "BLC1b-1-hi")
        del session["receipts"][token]
        self.write(self.app.native.staging_path, session)
        with patch("common.lib.calib_ops.run_dispatch") as retry:
            code, failed = self.commit(review)
        self.assertEqual(code, 200, failed)
        self.assertEqual(failed["job"]["status"], "failed")
        self.assertFalse(failed["job"]["settings_saved"])
        self.assertEqual(tuning.load(12, "K")["rows"], {})
        retry.assert_not_called()

    def test_new_failed_qa_releases_waiting_screen_and_allows_second_edit(self):
        self.stage_fit()
        with patch("common.lib.calib_ops.run_dispatch", return_value=(True, "queued")):
            code, result = self.commit(self.review())
        self.assertEqual(code, 200, result)
        path = self.directory / "lanes/bcin/calib_dispatch_state.json"
        state = backend.read(path)
        state["hold"].update(id="new-qa", rc=3)
        self.write(path, state)
        current = self.state()
        self.assertEqual(current["job"]["status"], "failed")
        self.assertEqual(current["staged"], {})
        self.assertEqual(current["gate"]["hold_id"], "new-qa")
        staged = self.stage_fit(amplitude=65.)
        self.assertIn("BLC1a-0-lo", staged["staged"])

    def test_stopped_lane_saves_settings_without_starting_anything(self):
        path = self.directory / "lanes/bcin/calib_dispatch_state.json"
        state = backend.read(path)
        state.update(status="stopped", hold={})
        self.write(path, state)
        self.stage_fit()
        review = self.review()
        self.assertTrue(review["gate"]["save_only"])
        self.assertTrue(review["gate"]["can_write"])
        with patch("common.lib.calib_ops.run_dispatch") as retry:
            code, saved = self.commit(review)
        self.assertEqual(code, 200, saved)
        self.assertEqual(saved["job"]["status"], "done")
        self.assertEqual(saved["staged"], {})
        self.assertIn("BLC1a_CTDC_plane0_lo_K", tuning.load(12, "K")["rows"])
        retry.assert_not_called()

    def test_changed_input_or_gate_cannot_write_old_preview(self):
        for change in ("input", "hold"):
            with self.subTest(change=change):
                self.stage_fit()
                review = self.review()
                if change == "input":
                    path = self.inputs["BcIn"]
                    info = path.stat()
                    import os
                    os.utime(path, ns=(info.st_atime_ns, info.st_mtime_ns + 1000000))
                else:
                    path = self.directory / "lanes/bcin/calib_dispatch_state.json"
                    state = backend.read(path)
                    state["hold"]["id"] = "different-hold"
                    self.write(path, state)
                with patch("common.lib.calib_ops.run_dispatch") as retry:
                    code, error = self.commit(review)
                self.assertEqual(code, 409, error)
                self.assertEqual(tuning.load(12, "K")["rows"], {})
                retry.assert_not_called()

    def test_empty_half_remains_readonly_without_invented_curve(self):
        path = self.inputs["BcIn"]
        with uproot.update(path) as root:
            values = np.ones((32, 20))
            values[:16] = 0
            root["BLC1a_CTDC_vs_HitPat_plane0_K"] = (values, np.arange(33) - .5,
                                                               np.arange(21, dtype=float))
        edit = self.edit()
        self.assertTrue(edit["readonly"])
        self.assertEqual(edit["automatic"]["curve"], [])
        self.assertIsNone(edit["automatic"]["t0"])
        with patch.object(self.app.native, "execute_preview") as preview:
            code, error = self.request("/fit", {"fingerprint": edit["fingerprint"], "key": "BLC1a-0-lo",
                "settings": {**self.settings, "function": "erfc", "range_mode": "fixed"}})
        self.assertEqual(code, 409, error)
        preview.assert_not_called()

    def test_dc_curve_is_seed_only_and_other_chamber_is_refused(self):
        state = self.state()
        settings = {**self.settings, "function": "erfc", "range_mode": "fixed"}
        code, curve = self.request("/curve", {"fingerprint": state["fingerprint"],
                                              "key": "BLC1a-0-lo", "settings": settings})
        self.assertEqual(code, 200, curve)
        self.assertTrue(curve["seed_only"])
        self.assertIsNone(curve["t0"])
        self.assertNotIn("receipt", curve)
        code, error = self.request("/fit", {"fingerprint": state["fingerprint"],
                                            "key": "BLC2a-0-lo", "settings": settings})
        self.assertEqual(code, 409, error)


if __name__ == "__main__":
    unittest.main()
