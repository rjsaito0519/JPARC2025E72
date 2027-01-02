"""Approved snapshot accounting, without reading experiment data."""
import contextlib
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from common.lib.calib_approval import subject_sha
from common.lib.qa_session import sha256_hex
from python.e72.storage import qa_usage


def snapshot(root):
    rows = []
    for mode, name in (("hdprm", "a.pdf"), ("t0", "b.pdf"), ("hdphc", "c.pdf")):
        pdf = dict(path=str(root / name), name=name, sha=sha256_hex(b"fixture", n=16), exec_id=mode)
        rows.append(dict(family="hodo", mode=mode, required=True, checks_ok=True,
                         final=mode == "hdphc", exec_id=mode, sealed=[pdf]))
    subject = dict(missing=[], qa_manifests=rows)
    return dict(status="approved", approval=dict(subject=subject, subject_sha=subject_sha(subject)))


class UsageTests(unittest.TestCase):
    def test_counts_inodes_across_stages_and_repeated_snapshots(self):
        root = Path("/fixture")
        state = snapshot(root)

        def measure(base, path):
            self.assertEqual(base, root)
            return (1, 2 if path.name == "c.pdf" else 1), 7, sha256_hex(b"fixture", n=16)

        with patch.object(qa_usage, "_measure", side_effect=measure):
            result = qa_usage.usage(root, [state, state])
        self.assertEqual(result["references"], 6)
        self.assertEqual(result["unique_files"], 2)
        self.assertEqual(result["unique_logical_bytes"], 14)

    def test_invalid_approvals_fail_before_pdf_access(self):
        root = Path("/fixture")
        for field, value in (("checks_ok", "false"), ("required", 1), ("exec_id", "other")):
            state = snapshot(root)
            approval = state["approval"]
            approval["subject"]["qa_manifests"][0][field] = value
            with patch.object(qa_usage, "_measure") as measure:
                with self.assertRaises(ValueError):
                    qa_usage.usage(root, [state])
                approval["subject_sha"] = subject_sha(approval["subject"])
                with self.assertRaises(ValueError):
                    qa_usage.usage(root, [state])
                measure.assert_not_called()

    def test_cli_hardlink_copy_mutation_and_link(self):
        if not os.environ.get("TMPDIR"):
            self.skipTest("requires a dedicated KEK personal TMPDIR")
        base = Path("/group/had/sks/Users/sryuta/tmp").resolve(strict=True)
        task = Path(os.environ["TMPDIR"])
        self.assertTrue(task.is_absolute())
        task = task.resolve(strict=True)
        self.assertIn(base, task.parents)
        self.assertEqual(task.stat().st_uid, os.getuid())
        self.assertEqual(task.stat().st_gid, base.stat().st_gid)
        self.assertEqual(task.stat().st_mode & 0o777, 0o750)
        self.addCleanup(os.umask, os.umask(0o027))
        with tempfile.TemporaryDirectory(dir=task) as tmp:
            root = Path(tmp)
            root.chmod(0o2750)
            (root / "a.pdf").write_bytes(b"fixture")
            os.link(root / "a.pdf", root / "b.pdf")
            copy = root / "c.pdf"
            copy.write_bytes(b"fixture")
            state = root / "state.json"
            state.write_text(json.dumps(snapshot(root)), encoding="utf-8")

            def invoke(expected, *options):
                out, err = io.StringIO(), io.StringIO()
                with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
                    code = qa_usage.main(["--root", str(root), *options, str(state)])
                self.assertEqual(code, expected, err.getvalue())
                if expected:
                    self.assertEqual(out.getvalue(), "")
                else:
                    self.assertEqual(json.loads(out.getvalue())["unique_logical_bytes"], 14)

            invoke(0)
            copy.write_bytes(b"changed")
            invoke(1)
            copy.rename(root / "changed.pdf")
            copy.symlink_to(root / "a.pdf")
            invoke(1)
            self.assertTrue(copy.is_symlink())

            archive = root / "archive/sealed_qa"
            relative = Path("run02710/qa_manifests/resi/dc.pdf")
            source = root / relative
            target = archive / relative
            source.parent.mkdir(parents=True)
            target.parent.mkdir(parents=True)
            target.write_bytes(b"fixture")
            source.symlink_to(target)
            saved = snapshot(root)
            approval = saved["approval"]
            row = approval["subject"]["qa_manifests"][-1]
            row.update(family="dc", chamber="bcin", mode="resi", exec_id="resi")
            row["sealed"][0].update(path=str(source), name=source.name, exec_id="resi")
            approval["subject_sha"] = subject_sha(approval["subject"])
            state.write_text(json.dumps(saved), encoding="utf-8")
            invoke(1)
            invoke(1, "--dc-archive", str(archive.parent))
            invoke(0, "--dc-archive", str(archive))
            target.rename(target.with_suffix(".original"))
            target.symlink_to(root / "a.pdf")
            invoke(1, "--dc-archive", str(archive))
            self.assertEqual(source.readlink(), target)
