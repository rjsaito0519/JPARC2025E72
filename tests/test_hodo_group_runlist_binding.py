"""Ordinary DC/D5 generation binds target group inputs without approval gates."""
import contextlib
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from calibration.scripts import create_runlist as create
from common.lib import hodo_group


class HodoGroupRunlistBindingTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="hodo-group-runlist-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.paths = {
            name: self.root / name.lower()
            for name in ("ANALYZER_DIR", "OUTPUT_DIR", "DATA_DIR", "SCRATCH_DIR", "DECODE_DIR")
        }
        self.paths["PARAM_DIR"] = self.paths["ANALYZER_DIR"] / "param"
        self.paths["BACKUP_DIR"] = self.root / "backup"
        for path in self.paths.values():
            path.mkdir(parents=True, exist_ok=True)
        self.addCleanup(patch.stopall)
        patch.multiple(create.config, **self.paths, SUB_DIR="e72").start()
        patch.object(create.calib_binary_pin, "pin_executable", return_value="/pinned/bin").start()
        patch.object(create.calib_runlist, "resolve_d5_mom", return_value=0.735).start()

        self.groups = self.root / "groups"
        self.groups.mkdir()
        original = hodo_group.group_for_run
        patch.object(hodo_group, "group_for_run",
                     side_effect=lambda run: original(run, self.groups)).start()
        self.write_group("target", [11, 12], 11, "kaon")
        self.write_group("dc_source", [21, 22], 21, "kaon")
        for key, info in create.PARAM_DEFS.items():
            self.write_param(info["dir"], "example/" + info["tpl"],
                             "CentralMomentum: 0.735\n" if key == "D5MTX:" else key + " example\n")
        self.seed_hodo(11, "K")
        self.seed_hodo(21, "K")
        for run in (11, 12, 21, 22, 31):
            self.write_param("USER", f"e72/UserParam_run{run:05d}", "own windows\n")
        template = self.paths["PARAM_DIR"] / "conf/example/analyzer_e72_example1.conf"
        template.parent.mkdir(parents=True)
        template.write_text("".join(
            key + " param/" + info["dir"] + "/example/" + info["tpl"] + "\n"
            for key, info in create.PARAM_DEFS.items()
        ))
        yml = self.paths["ANALYZER_DIR"] / "runmanager/runlist/myexample.yml"
        yml.parent.mkdir(parents=True)
        yml.write_text("DEFAULT:\n  queue: s\nRUN:\n")

    def write_group(self, name, runs, representative, particle):
        path = self.groups / (name + ".yml")
        path.write_text(
            "HODO_GROUP:\n"
            f"  runs: {runs}\n"
            f"  representative_run: {representative}\n"
            f"  calib_particle: {particle}\n"
        )

    def write_param(self, directory, name, content="fixture\n"):
        path = self.paths["PARAM_DIR"] / directory / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
        return path

    def seed_hodo(self, run, particle):
        return {
            "HDPRM:": self.write_param("HDPRM", f"e72/HodoParam_run{run:05d}_{particle}"),
            "HDPHC:": self.write_param("HDPHC", f"e72/HodoPHCParam_run{run:05d}_{particle}"),
        }

    def generate(self, mode, suffix=None, ref=None, run=12):
        if suffix is None:
            suffix = "K" if mode == "d5" else "K_resi"
        with contextlib.redirect_stdout(io.StringIO()):
            create.setup_calibration_run(run, create.MODES[mode], [suffix], ref, None)
        head = suffix.split("_")[0]
        return self.paths["PARAM_DIR"] / f"conf/e72/analyzer_run{run:05d}_{mode}_{head}.conf"

    def params(self, conf):
        return dict(line.split()[:2] for line in conf.read_text().splitlines() if line.strip())

    def assert_target_hodo(self, conf, representative=11, particle="K"):
        values = self.params(conf)
        self.assertEqual(values["HDPRM:"],
                         f"param/HDPRM/e72/HodoParam_run{representative:05d}_{particle}")
        self.assertEqual(values["HDPHC:"],
                         f"param/HDPHC/e72/HodoPHCParam_run{representative:05d}_{particle}")

    def test_target_group_overrides_own_files_and_foreign_dc_reference_in_all_lanes(self):
        self.seed_hodo(12, "K")
        for directory, name in (
            ("DCTDC", "DCTdcParam_run00022_K"),
            ("DCDRFT", "DCDriftParam_run00022_K.root"),
            ("DCGEO", "DCGeomParam_run00022_K"),
        ):
            self.write_param(directory, "e72/" + name)
        for mode in ("bcin", "bcout", "d5"):
            with self.subTest(mode=mode):
                conf = self.generate(mode, ref=22)
                self.assert_target_hodo(conf)
                params = self.params(conf)
                self.assertEqual(params["DCTDC:"], "param/DCTDC/e72/DCTdcParam_run00022_K")
                self.assertEqual(params["USER:"], "param/USER/e72/UserParam_run00012")
                if mode == "d5":
                    self.assertEqual(params["D5MTX:"], "param/TM/e72/D5TransferMatrix_run00012")

    def test_regeneration_corrects_existing_own_run_and_example_bindings(self):
        self.seed_hodo(12, "K")
        for mode in ("bcin", "bcout", "d5"):
            with self.subTest(mode=mode):
                conf = self.generate(mode)
                text = conf.read_text().replace("HodoParam_run00011_K", "HodoParam_run00012_K")
                text = text.replace("param/HDPHC/e72/HodoPHCParam_run00011_K",
                                    "param/HDPHC/example/HodoPHCParam_e72_example")
                conf.write_text(text)
                self.assert_target_hodo(self.generate(mode))

    def test_missing_representative_file_fails_before_any_generation_writes(self):
        (self.paths["PARAM_DIR"] / "HDPHC/e72/HodoPHCParam_run00011_K").unlink()
        self.seed_hodo(12, "K")
        for mode in ("bcin", "bcout", "d5"):
            with self.subTest(mode=mode):
                before = {str(p.relative_to(self.root)): p.read_bytes()
                          for p in self.root.rglob("*") if p.is_file()}
                with self.assertRaises(SystemExit):
                    self.generate(mode, ref=22)
                after = {str(p.relative_to(self.root)): p.read_bytes()
                         for p in self.root.rglob("*") if p.is_file()}
                self.assertEqual(before, after)

    def test_missing_representative_preserves_existing_conf_and_runlist(self):
        conf = self.generate("bcin")
        before = conf.read_bytes()
        yml = self.paths["ANALYZER_DIR"] / "runmanager/runlist/e72/bcin_run00012.yml"
        before_yml = yml.read_bytes()
        (self.paths["PARAM_DIR"] / "HDPRM/e72/HodoParam_run00011_K").unlink()
        with self.assertRaises(SystemExit):
            self.generate("bcin")
        self.assertEqual(conf.read_bytes(), before)
        self.assertEqual(yml.read_bytes(), before_yml)

    def test_particle_mismatch_is_rejected_before_any_conf_is_created(self):
        for mode in ("bcin", "bcout", "d5"):
            with self.subTest(mode=mode), self.assertRaises(SystemExit):
                self.generate(mode, "Pi" if mode == "d5" else "Pi_tdc")
        self.assertFalse((self.paths["PARAM_DIR"] / "conf/e72").exists())

    def test_suffix_zero_uses_configured_particle_for_both_dc_lanes(self):
        for mode in ("bcin", "bcout"):
            self.assert_target_hodo(self.generate(mode, "0"))
        self.write_group("target", [11, 12], 11, "pion")
        self.seed_hodo(11, "Pi")
        for mode in ("bcin", "bcout"):
            self.assert_target_hodo(self.generate(mode, "0"), particle="Pi")

    def test_live_bootstrap_parameters_work_without_any_approval_state(self):
        self.assertFalse((self.paths["OUTPUT_DIR"] / "calib").exists())
        # An empty PHC file can represent the initial no-correction state.
        self.write_param("HDPHC", "e72/HodoPHCParam_run00011_K", "")
        self.assert_target_hodo(self.generate("bcin", "K_tdc"))
        self.assertFalse((self.paths["OUTPUT_DIR"] / "calib").exists())

    def test_hodo_initial_and_iteration_keep_existing_bootstrap_and_reference_logic(self):
        (self.paths["PARAM_DIR"] / "HDPRM/e72/HodoParam_run00011_K").unlink()
        (self.paths["PARAM_DIR"] / "HDPHC/e72/HodoPHCParam_run00011_K").unlink()
        conf = self.generate("hodo", "0", run=11)
        values = self.params(conf)
        self.assertEqual(values["HDPRM:"], "param/HDPRM/example/HodoParam_e72_example")
        self.assertEqual(values["HDPHC:"], "param/HDPHC/e72/HodoPHCParam_run00011_0")
        self.seed_hodo(11, "K")
        conf = self.generate("hodo", "K_hdphc", ref=11)
        self.assert_target_hodo(conf)

    def test_no_group_retains_legacy_own_reference_and_example_fallbacks(self):
        self.seed_hodo(31, "K")
        conf = self.generate("bcin", run=31)
        self.assert_target_hodo(conf, representative=31)
        conf = self.generate("bcout", ref=21, run=31)
        self.assert_target_hodo(conf, representative=21)
        conf = self.generate("bcin", ref=99, run=31)
        self.assertEqual(self.params(conf)["HDPRM:"],
                         "param/HDPRM/example/HodoParam_e72_example")

    def test_ambiguous_target_membership_fails_before_generation(self):
        self.write_group("overlap", [12, 13], 13, "kaon")
        with self.assertRaises(SystemExit):
            self.generate("d5")
        self.assertFalse((self.paths["PARAM_DIR"] / "TM/e72").exists())

    def test_malformed_group_conf_fails_without_rewriting_conf_or_creating_runlist(self):
        for malformed in ("HDPHC: example\n",
                          "HDPRM: example\nHDPRM: other\nHDPHC: example\n",
                          "HDPRM:\nHDPHC: example\n"):
            with self.subTest(malformed=malformed):
                conf = self.paths["PARAM_DIR"] / "conf/e72/analyzer_run00012_bcin_K.conf"
                conf.parent.mkdir(parents=True, exist_ok=True)
                conf.write_text(malformed)
                with self.assertRaises(SystemExit):
                    self.generate("bcin")
                self.assertEqual(conf.read_text(), malformed)
                self.assertFalse((self.paths["ANALYZER_DIR"] /
                                  "runmanager/runlist/e72/bcin_run00012.yml").exists())

    def test_malformed_template_fails_before_conf_copy_or_runlist_publication(self):
        template = self.paths["PARAM_DIR"] / "conf/example/analyzer_e72_example1.conf"
        template.write_text("HDPRM: param/HDPRM/example/HodoParam_e72_example\n")
        with self.assertRaises(SystemExit):
            self.generate("d5")
        self.assertEqual([], list((self.paths["PARAM_DIR"] / "conf/e72").glob("*.conf")))
        self.assertFalse((self.paths["ANALYZER_DIR"] / "runmanager/runlist/e72/d5_run00012.yml").exists())


if __name__ == "__main__":
    unittest.main()
