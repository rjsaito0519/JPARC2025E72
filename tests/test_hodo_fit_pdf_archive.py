"""Check approval-gated PDF placement and refit isolation with local fixtures."""
import grp
import json
import os
import stat
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from common.lib import config, hodo_fit_pdf_archive, hodo_group, hodo_hdphc_rounds


class HodoFitPdfArchiveTests(unittest.TestCase):
    def test_pdf_already_in_mirrored_tree_stays_a_regular_file(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary).resolve()
            root = base / "group"
            root.mkdir()
            alias = base / "home"
            alias.symlink_to(root)
            target = root / "fit.pdf"
            target.write_bytes(b"%PDF-1.4 fixture")
            target.chmod(0o640)
            digest = hodo_hdphc_rounds.qa_session.file_sha256(target)
            self.assertFalse(hodo_fit_pdf_archive._place_pdf(
                alias / target.name, root, Path(target.name), os.getgid(), digest,
            ))
            self.assertFalse(target.is_symlink())
            self.assertEqual(target.read_bytes(), b"%PDF-1.4 fixture")

    def test_mirrored_layout_recognizes_the_exact_legacy_hodo_slot(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            legacy = base / "old"
            new = base / "new"
            relative = Path("hodo_groups/sample/hdphc_rounds/round_01/qa/fit.pdf")
            target = legacy / relative
            target.parent.mkdir(parents=True)
            target.write_bytes(b"%PDF-1.4 fixture")
            target.chmod(0o640)
            source = base / target.name
            source.symlink_to(target.resolve())
            digest = hodo_hdphc_rounds.qa_session.file_sha256(target)
            with self.assertRaises(ValueError):
                hodo_fit_pdf_archive._place_pdf(source, new, relative, os.getgid(), digest)
            self.assertFalse(hodo_fit_pdf_archive._place_pdf(
                source, new, relative, os.getgid(), digest, legacy_root=legacy.resolve(),
            ))
            self.assertTrue(source.samefile(target))

    def test_approval_refit_and_reapproval(self):
        with tempfile.TemporaryDirectory() as temporary:
            home = Path(temporary)
            settings = home / ".private/hodo-fit-pdf-archive.json"
            settings.parent.mkdir()
            shared = home / "shared"
            shared.mkdir()
            alias = home / "group"
            alias.symlink_to(shared)
            archive = shared / "fit_pdf_archive"
            archive.mkdir()
            archive.chmod(0o750)
            settings.write_text(json.dumps({
                "directory": str(alias / archive.name),
                "group": grp.getgrgid(os.getgid()).gr_name,
            }))

            run = 12345
            group = {"name": "sample", "representative_run": run}
            approval = {"step": "hodo_hdphc_adopt", "opts": {"group_config": "group.yml"}}
            with (
                patch.object(config, "OUTPUT_DIR", home / "results"),
                patch.object(config, "PARAM_DIR", home / "params"),
                patch.object(Path, "home", return_value=home),
                patch.object(hodo_group, "load_group", return_value=group),
                patch.dict(os.environ, {"E72_HODO_GROUP_NAME": group["name"]}),
            ):
                self.check_rounds(run, approval, archive, home, group["name"])

    def check_rounds(self, run, approval, archive, home, name):
        rounds = hodo_hdphc_rounds
        place = hodo_fit_pdf_archive.archive_approved_group
        param = rounds.hdphc_param_path(run, "Pi")
        param.parent.mkdir(parents=True)
        param.write_text("test parameter")
        original = b"%PDF-1.4\noriginal fit\n"
        refit = b"%PDF-1.4\nrefit\n"
        pdf = home / "fit.pdf"
        pdf.write_bytes(original)
        rounds.snapshot_round(run, 0, "Pi", {}, qa_paths=[pdf])
        record = rounds.snapshot_round(run, 1, "Pi", {}, qa_paths=[pdf])
        source = Path(record["qa_files"][0]["path"])
        status = hodo_group.status_path(name)
        status.write_text(json.dumps({"status": "awaiting_final_approval", "stage": "hdphc_adopt"}))
        with self.assertRaises(ValueError):
            place(run, approval, "first")
        self.assertFalse(source.is_symlink())
        self.assertEqual(list(archive.rglob("*.pdf")), [])

        status.write_text(json.dumps({
            "status": "approved", "stage": "hdphc_adopt", "approval": {"subject_sha": "first"},
        }))
        self.assertEqual(place(run, approval, "first"), 1)
        self.assertEqual(place(run, approval, "first"), 0)
        self.assertFalse((rounds.round_dir(run, 0) / "qa" / pdf.name).is_symlink())
        stored = source.resolve(strict=True)
        self.assertTrue(source.is_symlink())
        self.assertTrue(stored.is_relative_to(archive.resolve()))
        self.assertEqual(source.read_bytes(), original)
        self.assertEqual(stat.S_IMODE(stored.stat().st_mode), 0o640)

        pdf.write_bytes(refit)
        rounds.snapshot_round(run, 1, "Pi", {}, qa_paths=[pdf])
        self.assertFalse(source.is_symlink())
        self.assertEqual(source.read_bytes(), refit)
        self.assertEqual(stored.read_bytes(), original)
        status.write_text(json.dumps({
            "status": "approved", "stage": "hdphc_adopt", "approval": {"subject_sha": "second"},
        }))
        self.assertEqual(place(run, approval, "second"), 1)
        self.assertTrue(source.is_symlink())
        self.assertEqual(source.read_bytes(), refit)
        self.assertEqual(stored.read_bytes(), original)
        self.assertIn(".versions", source.resolve().parts)
        self.assertEqual(place(run, approval, "second"), 0)
        self.assertEqual(len(list(archive.rglob("*.pdf"))), 2)
