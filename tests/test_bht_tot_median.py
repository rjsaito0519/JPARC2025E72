"""BHT ToT median review stays isolated from other HDPRM quantities."""
import copy
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from common.lib import config, fit_overrides  # noqa: E402
SPEC = importlib.util.spec_from_file_location("bht_tot_median_web", REPO / "calibration/mip_web/mip_web.py")
web = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(web)


class BHTTotMedianTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.patchers = []
        for name in ("OUTPUT_DIR", "WORK_DIR", "PARAM_DIR", "DATA_DIR"):
            patcher = patch.object(config, name, self.root / name)
            patcher.start()
            self.addCleanup(patcher.stop)
        routing = patch.object(web.hodo_group, "resolve_representative_input",
                               side_effect=lambda run, default: (default, None))
        routing.start()
        self.addCleanup(routing.stop)
        self.app = web.HodoApp(2270, "K", "BHT", "tot")
        self.app.fingerprint = lambda: "source-token"
        self.app.gate = lambda: (_ for _ in ()).throw(ValueError("no gate"))
        self.app.bounds = lambda _key: [0., 100.]
        self.settings = {"parameters": [10., 50., 2., 0.], "range": [40., 60.],
                         "function": "median", "range_mode": "fixed"}
        self.result = {"success": True, "status": -1, "covariance": -1, "ndf": 0,
                       "parameters": [7., 51., 2., 0.], "range": [40., 60.],
                       "function": "median", "curve": [], "statistics": {
                           "valid": True, "window": [0., 100.], "range": [40., 60.],
                           "mean": 53., "median": 51., "window_median": 54.,
                           "entries": 7., "selected_entries": 7., "error": 1.2}}
        self.app.execute_preview = lambda *_args, **_kwargs: copy.deepcopy(self.result)

    def request(self, **extra):
        return {"fingerprint": "source-token", "key": "bht-2-u-tot", **extra}

    def test_only_bht_tot_accepts_fixed_median_and_exports_it(self):
        validated = fit_overrides.validate_hdprm_fit(self.settings, "tot")
        self.assertEqual("median", validated["function"])
        line = fit_overrides.hdprm_fit_line("bht-2-u-tot", "K", self.settings)
        self.assertEqual("bht-2-u-tot:K median fixed 40 60 10 50 2 0", line)
        with self.assertRaisesRegex(ValueError, "ADC MIP"):
            fit_overrides.validate_hdprm_fit(self.settings, "pedestal")
        with self.assertRaisesRegex(ValueError, "固定"):
            fit_overrides.validate_hdprm_fit({**self.settings, "range_mode": "auto"}, "tot")
        with self.assertRaisesRegex(ValueError, "ADC MIP"):
            fit_overrides.validate_hdprm_fit({**self.settings, "function": "mean"}, "tot")
        self.assertEqual("ToT channel", web.hodo_tuning.units("tot"))
        self.assertEqual(["gaussian", "landau", "median"], self.app.allowed_functions)

    def test_median_value_and_range_survive_stage_write_and_reload(self):
        fitted = self.app.fit(self.request(settings=self.settings))
        self.assertTrue(fitted["success"])
        self.assertEqual(51., fitted["statistics"]["median"])
        staged = self.app.stage(self.request(receipt=fitted["receipt"]))
        self.assertEqual("median", staged["staged"]["bht-2-u-tot"]["settings"]["function"])
        self.assertEqual([40., 60.], staged["staged"]["bht-2-u-tot"]["settings"]["range"])
        state_path = self.app.base / "lanes/hodo/calib_dispatch_state.json"
        state = {"status": "held", "index": 0, "finished": False,
                 "hold": {"id": "hold-tot", "source": "step_gate", "step": "hodo_hdprm", "rc": 0}}
        web.write_json(state_path, state)
        self.app.gate = lambda: (state_path, state, state["hold"])
        with patch("common.lib.calib_ops.run_dispatch", return_value=(True, "accepted")):
            self.app.write(self.request(revision=staged["revision"], hold_id="hold-tot"))
        saved = fit_overrides.load(2270)["fit"]["BHT"]["hdprm"]["bht-2-u-tot"]["tot_fit"]["K"]
        self.assertEqual("median", saved["function"])
        self.assertEqual([40., 60.], saved["range"])
        self.assertIn("bht-2-u-tot:K median fixed 40 60", fit_overrides.flat_hdprm_fit_path(2270).read_text())
        restored = web.HodoApp(2270, "K", "BHT", "tot")
        # Reload the same isolated source identity; never fall back to real group data.
        restored.fingerprint = self.app.fingerprint
        loaded = fit_overrides.load(2270)["fit"]["BHT"]["hdprm"]["bht-2-u-tot"]["tot_fit"]["K"]
        self.assertEqual("median", loaded["function"])
        self.assertEqual([40., 60.], loaded["range"])
        self.assertEqual(saved, loaded)
        self.assertEqual("running", restored.state()["job"]["status"])

    def test_write_confirmation_uses_each_staged_row_unit(self):
        html = (REPO / "calibration/mip_web/mip_web.html").read_text(encoding="utf-8")
        review = html.split("async function showReview()", 1)[1].split("function waiting(", 1)[0]
        self.assertNotIn("hodo_tuning", review)
        self.assertIn("const unit=reviewUnit(row)", review)
        self.assertEqual(4, review.count("${unit}"))
        self.assertIn("採用する中央値", review)
        self.assertIn("function reviewUnit(row){return ({mip:'ADC channel',pedestal:'ADC channel',tot:'ToT channel',tdc:'TDC channel'})[row.quantity]||axisUnit();}", html)

    def test_empty_range_cannot_be_staged_or_written(self):
        self.result.update(success=False, statistics={"valid": False})
        fitted = self.app.fit(self.request(settings=self.settings))
        self.assertFalse(fitted["success"])
        self.assertNotIn("receipt", fitted)
        self.assertFalse(self.app.state()["staged"])
        self.assertFalse(fit_overrides.overrides_path(2270).exists())


if __name__ == "__main__":
    unittest.main()
