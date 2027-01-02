import os
import getpass
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import yaml

from python.e72 import decode_policy as policy


class E72DecodePolicyTests(unittest.TestCase):
    def test_duplicate_keys_refused_before_planning_or_submission(self):
        from common.lib import calib_output_plan
        import io
        from contextlib import redirect_stderr, redirect_stdout

        for raw in ("RUN: {}\nRUN: {}\n",
                    "RUN: {run01234: {}, run01234: {}}",
                    "RUN: {run01234: {root: first.root, root: second.root}}",
                    "RUN: {run01234: {max_loop: 10, max_loop: -1}}"):
            with self.subTest(raw=raw):
                self.runlist.write_text(raw, encoding="utf-8")
                with self.assertRaisesRegex(policy.PolicyError, "duplicate runlist key"):
                    calib_output_plan.plan_decode(self.runlist)
                for option in ("--plan", "--check"):
                    with redirect_stderr(io.StringIO()) as err, redirect_stdout(io.StringIO()) as out:
                        self.assertEqual(policy.main([str(self.runlist), option]), 2)
                    self.assertIn("duplicate runlist key", err.getvalue())
                    self.assertEqual(out.getvalue(), "")

    def test_yaml_merge_allows_an_explicit_override(self):
        raw = "DEFAULT: &d {unit: 1}\nRUN: {run01234: {<<: *d, unit: 2}}"
        self.assertEqual(policy.load_runlist_yaml(raw)["RUN"]["run01234"]["unit"], 2)

    def setUp(self):
        parent = Path(os.environ["TMPDIR"]).resolve(strict=True)
        allowed = (Path("/group/had/sks/Users") / getpass.getuser() / "tmp").resolve(strict=True)
        info = parent.stat()
        if allowed not in parent.parents or info.st_uid != os.getuid():
            raise RuntimeError("Expected a task directory below personal tmp")
        if info.st_gid != allowed.stat().st_gid or info.st_mode & 0o777 != 0o750:
            raise RuntimeError("Unexpected task directory permissions")
        self.addCleanup(os.umask, os.umask(0o027))
        self.temp = tempfile.TemporaryDirectory(dir=parent)
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.base.chmod(0o2750)
        self.decode = self.base / "root"
        self.scratch = self.base / "scratch_root"
        self.runlist = self.base / "run.yml"
        self.binary = self.base / "bin" / "Hodoscope"
        self.binary.parent.mkdir()
        self.binary.write_bytes(b"test executable")
        self.binary.chmod(0o750)
        self.conf = self.base / "analyzer.conf"
        self.conf.write_text("fixture config\n", encoding="utf-8")
        self.data = self.base / "rawdata" / "run01234.dat"
        self.data.parent.mkdir()
        self.data.write_bytes(b"fixture input")
        self.patches = [
            patch.object(policy.config, "DECODE_DIR", self.decode),
            patch.object(policy.config, "SCRATCH_DIR", self.scratch),
            patch.object(policy.config, "DISPOSABLE_ROOT", self.base / "disposable_root"),
        ]
        for item in self.patches:
            item.start()
            self.addCleanup(item.stop)
    def _check_generated_cli(self, path, rows, generation):
        import json
        import shutil
        import subprocess
        import sys

        # A patch of generator.config does not cross the subprocess boundary.
        repo = Path(__file__).resolve().parents[1]
        isolated = self.base / ("validator_" + generation.name)
        for package in ("bin", "python/e72", "common", "common/lib"):
            directory = isolated / package
            directory.mkdir(parents=True, exist_ok=True)
            (directory / "__init__.py").touch()
        for relative in ("bin/e72-decode", "python/e72/decode_policy.py", "common/lib/config.py"):
            shutil.copyfile(repo / relative, isolated / relative)
        settings = isolated / "common/lib/paths.py"
        defaults = ("from pathlib import Path\n"
                    f"ANALYZER_DIR = Path({str(self.base)!r})\n"
                    "PARAM_DIR = ANALYZER_DIR / 'param'\n"
                    "DATA_DIR = OUTPUT_DIR = BACKUP_DIR = WORK_DIR = ANALYZER_DIR\n"
                    "DECODE_DIR = DATA_DIR / 'root'\n"
                    "DISPOSABLE_ROOT = DATA_DIR / 'disposable_root'\n")
        before = path.read_bytes()

        def check(scratch):
            settings.write_text(defaults + f"SCRATCH_DIR = Path({str(scratch)!r})\n", encoding="utf-8")
            result = subprocess.run(
                [sys.executable, "-B", str(isolated / "bin/e72-decode"), "--calib", "--check",
                 "--generation", "@run", str(path)], cwd=self.base, text=True, timeout=20,
                capture_output=True, env={k: v for k, v in os.environ.items() if k != "PYTHONPATH"})
            self.assertEqual(path.read_bytes(), before)
            for row in rows.values():
                self.assertFalse(os.path.lexists(row["root"]))
            return result

        rejected = check(self.base / "wrong_scratch")
        self.assertNotEqual(rejected.returncode, 0)
        self.assertIn("ROOT path escapes selected calib directory", rejected.stdout + rejected.stderr)
        accepted = check(self.scratch)
        self.assertEqual(accepted.returncode, 0, accepted.stderr + accepted.stdout)
        report = json.loads(accepted.stdout)
        self.assertEqual(report["errors"], [])
        self.assertCountEqual([(r["root"], r["conf"]) for r in report["rows"]],
                              [(r["root"], r["conf"]) for r in rows.values()])
        return report

    def test_d5_denied_backup_preserves_matrix(self):
        from calibration.scripts import create_runlist as generator

        matrix = self.base / "D5TransferMatrix_run02710"
        original = b"CentralMomentum: 0.735\n"
        matrix.write_bytes(original)
        with patch.object(generator, "backup_file", side_effect=PermissionError("denied")) as backup:
            generator.set_central_momentum(matrix, 0.735)
            backup.assert_not_called()
            with self.assertRaises(PermissionError):
                generator.set_central_momentum(matrix, 0.736)
            backup.assert_called_once_with(matrix)
        self.assertEqual(matrix.read_bytes(), original)

    def test_d5_and_bcout_generated_calibration_checks(self):
        from calibration.scripts import create_runlist as generator

        param = self.base / "param"
        user = param / "USER/e72/UserParam_run02710"
        user.parent.mkdir(parents=True)
        matrix = param / "TM/D5TransferMatrix_example.param"
        matrix.parent.mkdir()
        matrix.write_bytes(b"CentralMomentum: 0.735\n")
        template = param / "example.conf"
        runlists = self.base / "runmanager/runlist"
        (runlists / "e72").mkdir(parents=True)
        (runlists / "myexample.yml").write_text("DEFAULT: {}\nRUN:\n", encoding="utf-8")
        (self.base / "rawdata/run02710.dat").write_bytes(b"fixture input")
        previous = {}
        cases = [("d5", ["Pi", "K"], 0.735), ("d5", ["Pi", "K"], 0.735),
                 ("bcout", ["0"], None)]
        for index, (stage, suffixes, mom) in enumerate(cases, 1):
            mode = dict(generator.MODES[stage], tpl_yml="myexample.yml")
            binary = self.base / "bin" / Path(mode["bin"]).name
            binary.write_bytes(b"test executable")
            binary.chmod(0o750)
            generation = self.scratch / "run02710" / f"generation{index:04d}"
            generation.mkdir(parents=True, mode=0o750)
            user.write_bytes(f"input {index}".encode())
            template.write_text("USER: placeholder\n" + ("D5MTX: placeholder\n" if stage == "d5" else ""),
                                encoding="utf-8")
            with (patch.multiple(generator.config, ANALYZER_DIR=self.base, PARAM_DIR=param,
                                 OUTPUT_DIR=self.base, SUB_DIR="e72", SCRATCH_DIR=self.scratch,
                                 BACKUP_DIR=self.base / "backup"),
                  patch.object(generator, "resolve_conf_template", return_value=template),
                  patch.object(generator, "_run_generation_dir", return_value=generation),
                  patch.object(generator.calib_hodo_binding, "resolve_group_params", return_value={}),
                  patch.object(generator.calib_binary_pin, "pin_executable", return_value=str(binary))):
                path, _, _ = generator.setup_calibration_run(2710, mode, suffixes, None, mom)
            rows = yaml.safe_load(path.read_text(encoding="utf-8"))["RUN"]
            report = self._check_generated_cli(path, rows, generation)
            self.assertEqual(report["scope"], "calib")
            self.assertFalse(report["writes_performed"])
            prefix = {"d5": "D5", "bcout": "BcOut"}[stage]
            expected = [(f"run02710_{s}_{stage}", stage, f"run02710_{prefix}_{s}.root",
                         f"analyzer_run02710_{stage}_{s}.conf") for s in suffixes]
            observed = [(r["key"], r["lane"], Path(r["root"]).name, Path(r["conf"]).name)
                        for r in report["rows"]]
            self.assertCountEqual(observed, expected)
            for row in rows.values():
                conf = Path(row["conf"])
                self.assertEqual(conf.parent, generation)
                self.assertEqual(Path(row["root"]).parent, generation)
                entries = dict(line.split() for line in conf.read_text().splitlines())
                for key, source in [("USER:", user)] + ([("D5MTX:", matrix)] if stage == "d5" else []):
                    pinned = Path(entries[key])
                    self.assertTrue(pinned.is_relative_to(generation))
                    self.assertEqual(pinned.read_bytes(), source.read_bytes())
            for old, contents in previous.items():
                self.assertEqual(old.read_bytes(), contents, str(old))
            previous.update({p: p.read_bytes() for p in generation.rglob("*") if p.is_file()})

    def test_calibration_yaml_pins_stage_conf_and_inputs(self):
        from calibration.scripts import create_runlist as generator

        param = self.base / "param"
        param.mkdir()
        template = param / "example.conf"
        template.write_text("USER: placeholder\nCMAP: param/map\nDIGIT: param/digit\n", encoding="utf-8")
        for name in ("map", "digit"):
            (param / name).write_bytes(b"period")
        user = param / "USER" / "e72" / "UserParam_run01234"
        user.parent.mkdir(parents=True)
        runlists = self.base / "runmanager" / "runlist"
        (runlists / "e72").mkdir(parents=True)
        (runlists / "test.yml").write_text("DEFAULT: {}\nRUN:\n", encoding="utf-8")
        mode = dict(yml_prefix="bcin", mode_label="bcin", bin=str(self.binary),
                    root_prefix="BcIn", tpl_yml="test.yml", unit=2500, option="")
        generations = [self.scratch / "run01234" / f"generation{i:04d}" for i in (1, 2)]
        for directory in generations:
            directory.mkdir(parents=True, mode=0o750)
        snapshots = []
        with (patch.multiple(generator.config, ANALYZER_DIR=self.base, PARAM_DIR=param,
                             OUTPUT_DIR=self.base, SUB_DIR="e72", SCRATCH_DIR=self.scratch),
              patch.object(generator, "resolve_conf_template", return_value=template),
              patch.object(generator, "_run_generation_dir", side_effect=generations),
              patch.object(generator.calib_hodo_binding, "resolve_group_params", return_value={}),
              patch.object(generator.calib_binary_pin, "pin_executable", return_value=str(self.binary))):
            for generation, value in zip(generations, (b"first", b"second")):
                user.write_bytes(value)
                path, _, _ = generator.setup_calibration_run(1234, mode, ["Pi_tdc", "Pi_resi"], None, None)
                rows = yaml.safe_load(path.read_text(encoding="utf-8"))["RUN"]
                self.assertEqual(len(rows), 2)
                self._check_generated_cli(path, rows, generation)
                for row in rows.values():
                    conf = Path(row["conf"])
                    self.assertEqual(conf.parent, generation)
                    self.assertEqual(Path(row["root"]).parent, generation)
                    entries = dict(line.split() for line in conf.read_text().splitlines())
                    for ref in entries.values():
                        self.assertTrue(Path(ref).is_relative_to(generation))
                        self.assertEqual(Path(ref).stat().st_mode & 0o777, 0o640)
                    snapshots.append(Path(entries["USER:"]))
            previous_yaml = path.read_bytes()
            third = self.scratch / "run01234" / "generation0003"
            third.mkdir(mode=0o750)
            freeze = generator._freeze_calibration_conf
            frozen = []

            def change_after_first_stage(target, rows, sources):
                freeze(target, rows, sources)
                frozen.append(target)
                if len(frozen) == 1:
                    replacement = user.with_name("UserParam_replacement")
                    replacement.write_bytes(b"changed-between-stages")
                    replacement.replace(user)

            with (patch.object(generator, "_run_generation_dir", return_value=third),
                  patch.object(generator, "_freeze_calibration_conf", side_effect=change_after_first_stage)):
                with self.assertRaisesRegex(ValueError, "calibration input changed"):
                    generator.setup_calibration_run(1234, mode, ["Pi_tdc", "Pi_resi"], None, None)
            self.assertTrue(frozen)
            self.assertEqual(path.read_bytes(), previous_yaml)
            self.assertFalse(list(third.glob("*.root")))
        self.assertEqual(len(set(snapshots)), 4)
        self.assertEqual([p.read_bytes() for p in snapshots], [b"first"] * 2 + [b"second"] * 2)
        self.assertFalse(list((param / "conf").rglob("*.conf")))

    def test_allocated_generations_are_checked_per_run_without_writes(self):
        rows = {}
        for run, generation in ((1234, "generation0001"), (1235, "generation0017")):
            tag = f"run{run:05d}"
            data = self.data.with_name(tag + ".dat")
            data.write_bytes(b"fixture")
            root = self.scratch / tag / generation / f"{tag}_Hodo_Pi.root"
            root.parent.mkdir(parents=True, mode=0o750)
            rows[tag] = dict(root=str(root), bin=str(self.binary), conf=str(self.conf),
                             data=str(data), unit=2500)
        self.runlist.write_text(yaml.safe_dump({"WORKDIR": str(self.base), "DEFAULT": {}, "RUN": rows}), encoding="utf-8")
        args = [str(self.runlist), "--calib", "--check", "--generation"]
        self.assertEqual(policy.main(args + ["@run"]), 0)
        self.assertEqual(policy.main(args + ["generation0001"]), 2)
        self.assertFalse(any(Path(row["root"]).exists() for row in rows.values()))
        parent = self.scratch / "run01235"
        moved = self.base / "outside"
        parent.rename(moved)
        parent.symlink_to(moved, target_is_directory=True)
        self.assertEqual(policy.main(args + ["@run"]), 2)
        self.assertEqual(list((moved / "generation0017").iterdir()), [])

    def write(self, root, scope, label="run01234_Pi_hdphc_hodo:"):
        self.runlist.write_text(yaml.safe_dump({
            "DEFAULT": {},
            "WORKDIR": str(self.base),
            "E72_DECODE_POLICY": {"scope": scope, "full_statistics": True,
                "partial_statistics": True, "final_parameters": True, "qa_complete": True,
                "human_approved": True, "stage": "final"},
            "RUN": {label: {"label": label, "root": str(root), "bin": str(self.binary),
                "conf": str(self.conf), "data": str(self.data), "unit": 2500}},
        }), encoding="utf-8")

    def test_formal_requires_canonical_final_root_and_is_read_only(self):
        root = self.decode / "run01234" / "run01234_Hodo_hdphc_Pi.root"
        self.write(root, "formal")
        with patch.object(policy, "_verify_formal_approval"):
            plan = policy.inspect_runlist(self.runlist)
        self.assertEqual("formal", plan["scope"])
        self.assertFalse(root.parent.exists())
        self.assertFalse(plan["writes_performed"])

    def test_formal_accepts_canonical_final_resi_output(self):
        root = self.decode / "run01234" / "run01234_BcIn_resi_Pi.root"
        self.write(root, "formal", "run01234_Pi_resi_bcin:")
        with patch.object(policy, "_verify_formal_approval"):
            plan = policy.inspect_runlist(self.runlist)
        self.assertEqual(str(root), plan["rows"][0]["root"])

    def test_manager_paths_must_not_change_during_preflight(self):
        root = self.scratch / "run01234" / "g1" / "run01234_Hodo_Pi.root"
        self.write(root, "calib")
        doc = yaml.safe_load(self.runlist.read_text(encoding="utf-8"))
        row = next(iter(doc["RUN"].values()))
        for field, value in (("bin", "~/bin/Hodoscope"), ("conf", "link/../analyzer.conf"),
                             ("data", ["rawdata/run01234.dat"]), ("root", str(root) + "/")):
            with self.subTest(field=field), patch.dict(row, {field: value}):
                self.runlist.write_text(yaml.safe_dump(doc), encoding="utf-8")
                with self.assertRaisesRegex(policy.PolicyError, "runlist path"):
                    policy.inspect_runlist(self.runlist, calib=True, generation="g1")
        self.assertFalse(root.parent.exists())

    def test_effective_defaults_and_run_overrides(self):
        root = self.scratch / "run01234" / "g1" / "run01234_Hodo_Pi.root"
        self.write(root, "calib")
        doc = yaml.safe_load(self.runlist.read_text(encoding="utf-8"))
        row = next(iter(doc["RUN"].values()))
        defaults = {name: row.pop(name) for name in ("unit", "conf", "data")}
        defaults["label"] = "run01235_Pi_hdphc_hodo:"
        row.pop("label", None)

        def inspect():
            self.runlist.write_text(yaml.safe_dump(doc), encoding="utf-8")
            return policy.inspect_runlist(self.runlist, calib=True, generation="g1")

        for invalid in (None, [], "bad"):
            doc["DEFAULT"] = invalid
            with self.assertRaisesRegex(policy.PolicyError, "DEFAULT"):
                inspect()
        doc["DEFAULT"] = defaults
        with self.assertRaisesRegex(policy.PolicyError, "conflicting run"):
            inspect()
        row["label"] = "run01234_Pi_hdphc_hodo:"
        self.assertEqual(inspect()["rows"][0]["root"], str(root))
        row["unit"] = None
        with self.assertRaisesRegex(policy.PolicyError, "positive integer"):
            inspect()

    def test_partial_study_plan_is_checked_without_tempfile(self):
        import io
        from contextlib import redirect_stdout

        root = self.base / "disposable_root" / "probe" / "run01234" / "run01234_TPC.root"
        self.write(root, "study", "run01234_tpchit:")
        doc = yaml.safe_load(self.runlist.read_text(encoding="utf-8"))
        del doc["E72_DECODE_POLICY"]
        doc["DEFAULT"] = {"nevents": 250}
        self.runlist.write_text(yaml.safe_dump(doc), encoding="utf-8")
        original = self.runlist.read_bytes()
        output = io.StringIO()
        with patch("tempfile.NamedTemporaryFile", side_effect=AssertionError("temporary write")), redirect_stdout(output):
            rc = policy.main([str(self.runlist), "--study", "probe", "--plan"])
        self.assertEqual(rc, 0)
        planned = yaml.safe_load(output.getvalue())
        self.assertEqual(planned["DEFAULT"]["nevents"], 250)
        self.assertEqual(next(iter(planned["RUN"].values()))["root"], str(root))
        self.assertEqual(self.runlist.read_bytes(), original)
        self.assertFalse(root.exists())
        for kwargs in ({}, {"calib": True, "generation": "g1"}):
            with self.assertRaisesRegex(policy.PolicyError, "event/entry limit"):
                policy.inspect_runlist(self.runlist, **kwargs)
        for invalid in (True, 1.5, float("nan"), "250"):
            with self.assertRaisesRegex(policy.PolicyError, "integer"):
                policy._check_event_limits({"RUN": [{"nevents": invalid}]}, study=True)

    def test_analyzer_run_and_workdir_are_unambiguous(self):
        root = self.scratch / "run01234" / "g1" / "run01234_Hodo_hdphc_Pi.root"
        self.write(root, "calib")
        doc = yaml.safe_load(self.runlist.read_text(encoding="utf-8"))
        doc["DEFAULT"] = {}
        for value in (None, ".", "relative", str(self.base / "missing")):
            with self.subTest(workdir=value):
                changed = dict(doc, WORKDIR=value)
                if value is None:
                    del changed["WORKDIR"]
                self.runlist.write_text(yaml.safe_dump(changed), encoding="utf-8")
                with self.assertRaisesRegex(policy.PolicyError, "WORKDIR"):
                    policy.inspect_runlist(self.runlist, calib=True, generation="g1")
        row = next(iter(doc["RUN"].values()))
        for key in ("run01235", "run012340", 1235):
            with self.subTest(key=key):
                doc["RUN"] = {key: row}
                self.runlist.write_text(yaml.safe_dump(doc), encoding="utf-8")
                with self.assertRaisesRegex(policy.PolicyError, "run number"):
                    policy.inspect_runlist(self.runlist, calib=True, generation="g1")
        self.assertFalse(root.exists())

    def test_calib_is_confined_to_scratch_run_directory(self):
        root = self.scratch / "run01234" / "g1" / "run01234_Hodo_hdphc_Pi.root"
        self.write(root, "calib")
        self.assertEqual("calib", policy.inspect_runlist(self.runlist, calib=True, generation="g1")["scope"])
        escaped = self.decode / "run01234" / root.name
        self.write(escaped, "calib")
        with self.assertRaisesRegex(policy.PolicyError, "escapes"):
            policy.inspect_runlist(self.runlist, calib=True, generation="g1")

    def test_study_requires_exact_disposable_case_subtree(self):
        root = self.base / "disposable_root" / "phase-a" / "run01234" / "run01234_TPC.root"
        self.write(root, "study", "run01234_tpchit:")
        self.assertEqual("study", policy.inspect_runlist(self.runlist, study="phase-a")["scope"])
        with self.assertRaisesRegex(policy.PolicyError, "escapes"):
            policy.inspect_runlist(self.runlist, study="phase-b")
        with self.assertRaises(policy.PolicyError):
            policy.inspect_runlist(self.runlist, study="../escape")

    def test_conflicting_scope_metadata_and_existing_target_fail_closed(self):
        root = self.decode / "run01234" / "run01234_Hodo_hdphc_Pi.root"
        self.write(root, "formal")
        doc = yaml.safe_load(self.runlist.read_text())
        doc["E72_DECODE_POLICY"]["scope"] = "study"
        self.runlist.write_text(yaml.safe_dump(doc), encoding="utf-8")
        with self.assertRaisesRegex(policy.PolicyError, "conflicts"):
            policy.inspect_runlist(self.runlist)
        self.write(root, "formal")
        root.parent.mkdir(parents=True)
        root.write_bytes(b"preserve")
        with patch.object(policy, "_verify_formal_approval"):
            with self.assertRaisesRegex(policy.PolicyError, "already present"):
                policy.inspect_runlist(self.runlist)
        self.assertEqual(b"preserve", root.read_bytes())

    def test_generator_style_yaml_without_policy_block_is_accepted_for_calib_and_study(self):
        root = self.scratch / "run01234" / "g1" / "run01234_Hodo_hdphc_Pi.root"
        self.write(root, "calib")
        doc = yaml.safe_load(self.runlist.read_text(encoding="utf-8"))
        del doc["E72_DECODE_POLICY"]
        self.runlist.write_text(yaml.safe_dump(doc), encoding="utf-8")
        self.assertEqual("calib", policy.inspect_runlist(self.runlist, calib=True, generation="g1")["scope"])

        root = self.base / "disposable_root" / "phase-a" / "run01234" / "run01234_TPC.root"
        self.write(root, "study", "run01234_tpchit:")
        doc = yaml.safe_load(self.runlist.read_text(encoding="utf-8"))
        del doc["E72_DECODE_POLICY"]
        self.runlist.write_text(yaml.safe_dump(doc), encoding="utf-8")
        self.assertEqual("study", policy.inspect_runlist(self.runlist, study="phase-a")["scope"])

    def test_full_statistics_claim_does_not_override_explicit_event_limit(self):
        root = self.scratch / "run01234" / "g1" / "run01234_Hodo_hdphc_Pi.root"
        self.write(root, "calib")
        doc = yaml.safe_load(self.runlist.read_text(encoding="utf-8"))
        doc["DEFAULT"] = {"max_events": 1000}
        self.runlist.write_text(yaml.safe_dump(doc), encoding="utf-8")
        with self.assertRaisesRegex(policy.PolicyError, "event/entry limit"):
            policy.inspect_runlist(self.runlist, calib=True, generation="g1")
        doc["DEFAULT"] = {}
        next(iter(doc["RUN"].values()))["option"] = "--max-events 2500"
        self.runlist.write_text(yaml.safe_dump(doc), encoding="utf-8")
        with self.assertRaisesRegex(policy.PolicyError, "event/entry limit"):
            policy.inspect_runlist(self.runlist, calib=True, generation="g1")

    def test_input_filename_run_mismatch_is_rejected(self):
        root = self.scratch / "run01234" / "g1" / "run01234_Hodo_hdphc_Pi.root"
        self.write(root, "calib")
        doc = yaml.safe_load(self.runlist.read_text(encoding="utf-8"))
        doc["RUN"]["run01234_Pi_hdphc_hodo:"]["data"] = "rawdata/run01235.dat"
        self.runlist.write_text(yaml.safe_dump(doc), encoding="utf-8")
        with self.assertRaisesRegex(policy.PolicyError, "input data run number conflicts"):
            policy.inspect_runlist(self.runlist, calib=True, generation="g1")

    def test_plan_prints_revalidated_reassigned_yaml_without_mutating_source(self):
        source_root = self.decode / "run01234" / "study" / "phase-a" / "run01234_TPC.root"
        self.write(source_root, "study", "run01234_tpchit:")
        before = self.runlist.read_bytes()
        with patch.dict(os.environ, {"TMPDIR": str(Path(os.environ["TMPDIR"]).resolve())}):
            from contextlib import redirect_stdout
            import io
            output = io.StringIO()
            with redirect_stdout(output):
                rc = policy.main([str(self.runlist), "--study", "case-a", "--plan"])
        self.assertEqual(0, rc)
        self.assertEqual(before, self.runlist.read_bytes())
        planned = yaml.safe_load(output.getvalue())
        expected = self.base / "disposable_root" / "case-a" / "run01234" / source_root.name
        self.assertEqual(str(expected), planned["RUN"]["run01234_tpchit:"]["root"])
        self.assertEqual(str(self.conf), planned["RUN"]["run01234_tpchit:"]["conf"])
        self.assertFalse(expected.parent.exists())

    def test_formal_approval_snapshot_fails_closed(self):
        with patch("common.lib.calib_snapshot.snapshot_run", return_value={
                "consistent": True, "lanes": {"hodo": {"status": "approved",
                    "approval": "照合済み", "process_complete": True}}}):
            policy._verify_formal_approval(1234, "hodo")
        with patch("common.lib.calib_snapshot.snapshot_run", return_value={
                "consistent": True, "lanes": {"hodo": {"status": "awaiting_final_approval"}}}):
            with self.assertRaisesRegex(policy.PolicyError, "manually approved"):
                policy._verify_formal_approval(1234, "hodo")

    def test_mixed_mode_and_duplicate_output_are_rejected(self):
        root = self.decode / "run01234" / "run01234_Hodo_hdphc_Pi.root"
        self.write(root, "formal")
        with self.assertRaisesRegex(policy.PolicyError, "cannot be combined"):
            policy.inspect_runlist(self.runlist, calib=True, study="case")
        doc = yaml.safe_load(self.runlist.read_text())
        doc["RUN"]["run01234_K_hdphc_hodo:"] = {
            "label": "run01234_K_hdphc_hodo:", "root": str(root),
            "bin": str(self.binary), "conf": str(self.conf), "data": str(self.data), "unit": 2500}
        self.runlist.write_text(yaml.safe_dump(doc), encoding="utf-8")
        with patch.object(policy, "_verify_formal_approval"):
            with self.assertRaisesRegex(policy.PolicyError, "same ROOT"):
                policy.inspect_runlist(self.runlist)


if __name__ == "__main__":
    unittest.main()
