"""D5 run-set names are stable and do not collide for distinct run columns."""
import importlib.util
from pathlib import Path
import unittest

from common.lib import runlist_names

REPO = Path(__file__).resolve().parents[1]


class GenerationTests(unittest.TestCase):
    def test_only_mkdir_winner_can_use_a_generation(self):
        from unittest.mock import call, patch
        from calibration.scripts import create_runlist as runs

        parent = Path("scratch/run03774")
        winner = parent / "generation0003"
        with patch.object(runs, "_ensure_new_study_dir") as check, \
                patch.object(Path, "mkdir", autospec=True, side_effect=[
                    FileExistsError(), FileExistsError(), None]) as mkdir, \
                patch.object(runs.os, "chmod") as chmod:
            self.assertEqual(runs._next_generation_dir(parent), winner)
            self.assertEqual(mkdir.call_args_list, [
                call(parent / f"generation{i:04d}", mode=0o750) for i in range(1, 4)])
            chmod.assert_called_once_with(winner, 0o2750)
            self.assertEqual(check.call_args_list, [call(parent.parent), call(parent), call(winner)])

    def test_permission_failure_is_not_a_collision(self):
        from unittest.mock import patch
        from calibration.scripts import create_runlist as runs

        with patch.object(runs, "_ensure_new_study_dir"), \
                patch.object(Path, "mkdir", side_effect=PermissionError()), \
                patch.object(runs.os, "chmod") as chmod:
            with self.assertRaises(PermissionError):
                runs._next_generation_dir(Path("scratch/run03774"))
            chmod.assert_not_called()


class RunlistNameTests(unittest.TestCase):
    def test_runlist_header_pins_analyzer_and_keeps_defaults(self):
        import yaml
        for template, expected in (("WORKDIR: .\nDEFAULT:\n  unit: 20\n", {"unit": 20}), ("", {})):
            lines = (template + "RUN: # template\n  stale: {}\n").splitlines(True)
            header = runlist_names.runlist_header(lines, REPO)
            self.assertEqual(header.count("WORKDIR:"), 1)
            doc = yaml.safe_load(header + "  run01234: {}\n")
            self.assertEqual(doc["WORKDIR"], str(REPO.resolve()))
            self.assertEqual(doc["DEFAULT"], expected)
            self.assertEqual(doc["RUN"], {"run01234": {}})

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

    def test_batch_wrappers_distinguish_run_sets(self):
        from calibration.scripts import dst_create_runlist as dst

        spec = importlib.util.spec_from_file_location(
            "create_runlist_names_test", REPO / "calibration/scripts/create_runlist.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        for prefix, name in (
            ("hodo", lambda runs: module.batch_runlist_name("hodo", runs)),
            ("dst_tpchelix", lambda runs: dst.batch_runlist_name(dst.MODES["tpchelix"], runs)),
        ):
            with self.subTest(prefix=prefix):
                first = [2652, 2653, 2656]
                self.assertNotEqual(name(first), name([2652, 2654, 2656]))
                self.assertEqual(name(first), name(first[::-1]))
                self.assertEqual(name([2652]), f"{prefix}_run02652.yml")
        delegated = module.batch_runlist_name("d5", [2652, 2653, 2656], "Pi")
        self.assertEqual(delegated, runlist_names.batch_runlist_name("d5", [2652, 2653, 2656], "Pi"))


class RunlistDryRunTests(unittest.TestCase):
    def test_generators_do_not_enter_setup(self):
        from unittest.mock import patch
        from calibration.scripts import create_runlist as create, dst_create_runlist as dst

        with patch.object(dst, "check_required_inputs", return_value=[]):
            for module, flags, setup in (
                (create, ["--hodo", "2710", "0"], "setup_calibration_run"),
                (create, ["--tpchit", "2710"], "setup_tpchit_run"),
                (dst, ["--tpchelix", "2710"], "setup_dst_run"),
            ):
                with self.subTest(flags=flags), patch("sys.argv", ["runlist", "--dry-run", *flags]):
                    with patch.object(module, setup, side_effect=AssertionError("unexpected setup")):
                        module.main()

    def test_dst_missing_input_checks_all_runs_without_writes(self):
        from unittest.mock import patch
        from calibration.scripts import dst_create_runlist as dst

        argv = ["dst_create_runlist", "--dry-run", "--tpchelix", "2710", "2711"]
        with patch("sys.argv", argv), patch.object(dst, "setup_dst_run") as setup:
            with patch.object(dst, "check_required_inputs", side_effect=[["missing"], []]) as check:
                with self.assertRaises(SystemExit) as error:
                    dst.main()
                self.assertEqual(error.exception.code, 1)
                self.assertEqual([c.args[0] for c in check.call_args_list], [2710, 2711])
                setup.assert_not_called()

    def test_dst_setup_only_targets_new_scratch_generation(self):
        from unittest.mock import patch
        from calibration.scripts import create_runlist as create, dst_create_runlist as dst

        generation = Path("/fixture/scratch/run02710/generation0002")
        with patch.object(create, "_run_generation_dir", return_value=generation) as allocate, \
                patch.object(dst, "check_required_inputs", return_value=[]), \
                patch.object(dst, "ensure_dst_conf", return_value="fixture.conf"), \
                patch.object(dst, "ensure_data_symlink", side_effect=AssertionError("early link")), \
                patch.object(dst, "write_dst_runlist") as write, patch.object(Path, "mkdir") as mkdir:
            _, alias, root, info = dst.setup_dst_run(2710, dst.MODES["tpchelix"], None)
            allocate.assert_called_once_with(2710)
            mkdir.assert_not_called()
            write.assert_called_once()
            self.assertEqual(root, generation / "run02710_TPCHelix.root")
            self.assertEqual(info["root"], str(root))
            self.assertEqual(alias, dst.config.DATA_DIR / root.name)


if __name__ == "__main__":
    unittest.main()
