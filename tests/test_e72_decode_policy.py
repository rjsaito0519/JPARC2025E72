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
        del doc["DEFAULT"]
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
