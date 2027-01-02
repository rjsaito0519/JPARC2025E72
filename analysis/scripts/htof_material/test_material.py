import unittest
from math import hypot, isnan, nan
from pathlib import Path

from material import C, MASS, expected, residual_shift, calibration_pairs
from projection import project_event


class Study(unittest.TestCase):
    def test_constant(self):
        for pdg in (-211, 321, 2212):
            t = expected([(0, .4), (30, .4)], pdg, 30, 1)
            self.assertAlmostEqual(t, 30*hypot(.4, MASS[abs(pdg)])/(.4*C))

    def test_decomposition(self):
        args = ([(0, .6), (5, .55), (10, .48)], 2212, 10, 2, 11, .45)
        r = residual_shift(*args, gf_y0=.50)
        self.assertLess(r["transport"], 0)
        self.assertAlmostEqual(r["total"], sum(r[k] for k in
                               ("length", "same_plane", "reference", "transport")))
        self.assertIsNone(residual_shift(*args)["reference"])

    def test_invalid(self):
        for points in ([], [(0, 1), (1, 0)], [(0, nan), (1, 1)],
                       [(0, 1), (-1, 1)], [(0, 1), (2, 1)]):
            with self.assertRaises(ValueError):
                expected(points, 211, 1, 1)

    def test_split(self):
        with self.assertRaises(ValueError):
            calibration_pairs([1, 2], [2])
        self.assertEqual(calibration_pairs([42], [43])[0][1], "run00042_TPCHelixHTOF.root")

    def test_projection(self):
        row = dict(pid=1, seg_match=1, vertex_source=1, extrap_seg=5, extrap_plane=0,
                   match_cl_seg=5, match_hit_seg=5, match_raw_seg=5, htof_adc_u=90,
                   htof_adc_d=90, htof_adc_s=90, is_beam=0, is_accidental=0,
                   t_beam=2., t_sec=1.7, dt_pi=.4, p_vtx=.45)
        event = dict(run_number=42, event_number=8, time0_seg_corr=.12,
                     **{k: [v]*6 for k, v in row.items()})
        event["pid"][4] = 3
        path = dict(run_number=42, event_number=8, plane=0, cluster=2, segment=5,
                    material=True, pdg=211, points=[(0, .51), (30, .48)], length_cm=30)
        paths = {i: dict(path, track=i) for i in range(5)}
        paths[2]["cluster"] = 3
        paths[3]["pdg"] = 2212
        args = event, dict.fromkeys(range(6), 2), paths
        dst, status = project_event(*args, [42], [43], 1)
        self.assertEqual(status, ["ok", "duplicate_hit_segment", "key_mismatch",
                                  "wrong_hypothesis", "tag", "missing_path"])
        self.assertTrue(all(isnan(x) for x in dst["dt_pi"][1:]))
        self.assertEqual(event["dt_pi"], [.4]*6)
        self.assertAlmostEqual(2+1.7-dst["dt_pi"][0]+.12,
                               2.12+expected(path["points"], 211, 30, 1))
        with self.assertRaises(ValueError):
            project_event(*args, [43], [42], 1)

    def test_consumer_contract(self):
        root = Path(__file__).resolve().parents[3]/"calibration"
        cpp = (root/"src/HTOF_Calib.cpp").read_text()
        runner = (root/"scripts/run_hodo.py").read_text()
        self.assertIn("(*t_sec)[it] - (*dt_pi)[it]", cpp)
        self.assertIn("tof_calc_pi + *time0_seg_corr", cpp)
        self.assertIn("tof_offset_min_p = 0.20", cpp)
        self.assertIn('f"run{run:05d}_TPCHelixHTOF.root"', runner)


if __name__ == "__main__":
    unittest.main()
