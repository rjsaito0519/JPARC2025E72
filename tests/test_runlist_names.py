"""D5 run-set names are stable and do not collide for distinct run columns."""
import importlib.util
from pathlib import Path
import unittest

from common.lib import runlist_names

REPO = Path(__file__).resolve().parents[1]


class RunlistNameTests(unittest.TestCase):
    def test_d5_collision_pair_has_distinct_names(self):
        first = [2652, 2653, 2656]
        second = [2652, 2655, 2656]
        self.assertNotEqual(runlist_names.batch_runlist_name("d5", first, "Pi"),
                            runlist_names.batch_runlist_name("d5", second, "Pi"))

    def test_names_are_stable_order_sensitive_and_particle_specific(self):
        runs = [2652, 2653, 2656]
        expected = runlist_names.batch_runlist_name("d5", runs, "Pi")
        self.assertEqual(expected, runlist_names.batch_runlist_name("d5", runs, "Pi"))
        self.assertNotEqual(expected, runlist_names.batch_runlist_name("d5", runs[::-1], "Pi"))
        self.assertNotEqual(expected, runlist_names.batch_runlist_name("d5", runs, "K"))

    def test_single_run_names_remain_unchanged(self):
        self.assertEqual("d5_run02652.yml", runlist_names.batch_runlist_name("d5", [2652], "Pi"))
        self.assertEqual("02652_Pi", runlist_names.d5_runs_label([2652], "Pi"))
        self.assertEqual("02652", runlist_names.d5_runs_label([2652], "K"))

    def test_d5_summary_labels_disambiguate_multi_run_inputs(self):
        self.assertNotEqual(runlist_names.d5_runs_label([2652, 2653, 2656], "Pi"),
                            runlist_names.d5_runs_label([2652, 2655, 2656], "Pi"))
        self.assertNotEqual(runlist_names.d5_runs_label([2652, 2653, 2656], "Pi"),
                            runlist_names.d5_runs_label([2652, 2653, 2656], "K"))

    def test_create_runlist_wrapper_keeps_generic_names_and_uses_d5_digest(self):
        spec = importlib.util.spec_from_file_location(
            "create_runlist_names_test", REPO / "calibration/scripts/create_runlist.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self.assertEqual("hodo_02652-02656_3runs.yml",
                         module.batch_runlist_name("hodo", [2652, 2653, 2656]))
        delegated = module.batch_runlist_name("d5", [2652, 2653, 2656], "Pi")
        self.assertEqual(delegated, runlist_names.batch_runlist_name("d5", [2652, 2653, 2656], "Pi"))


if __name__ == "__main__":
    unittest.main()
