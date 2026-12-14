"""Public documentation checks use synthetic data and never export matches."""
from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from common.lib import wiki_public_guard as guard


class PublicWikiBoundaryTests(unittest.TestCase):
    def test_general_scientific_concept_is_allowed(self):
        text = "較正では検出器応答を評価する。時間と距離の関係を求め、独立なデータで残差を確認する。"
        self.assertEqual([], guard.scan_text("Concepts.md", text))

    def test_operational_terms_next_to_japanese_are_caught(self):
        for text in ("通常bsub投入", "実行先はcw04です", "対象run00001を確認", "旧PID12345は停止"):
            with self.subTest(text=text):
                self.assertTrue(guard.scan_text("Concepts.md", text))

    def test_private_path_and_link_are_caught(self):
        for text in ("/home/example/project", "https://docs.google.com/spreadsheets/d/EXAMPLE"):
            with self.subTest(kind=text.split("/")[0]):
                self.assertTrue(guard.scan_text("Concepts.md", text))

    def test_permission_instructions_are_not_scientific_concepts(self):
        self.assertTrue(guard.scan_text("Concepts.md", "依頼を許可として扱う"))
        self.assertTrue(guard.scan_text("Concepts.md", "本人の承認が必要"))
        self.assertTrue(guard.scan_text("Concepts.md", "AGENTS.mdに記録"))

    def test_diagnostics_do_not_echo_private_text(self):
        text = "/home/example/PRIVATE_DETAIL"
        result = guard.scan_text("Concepts.md", text)
        report = json.dumps(result)
        self.assertNotIn("PRIVATE_DETAIL", report)
        self.assertEqual({"file", "line", "rule"}, set(result[0]))

    def test_private_directory_is_flagged_without_reading_its_contents(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "Concepts.md").write_text("検出器応答を較正する。")
            (root / ".work").mkdir()
            (root / ".work" / "notes.md").write_text("PRIVATE_DETAIL")
            result = guard.scan_worktree(root)
            self.assertEqual(1, len(result))
            self.assertEqual("private_directory_or_symlink", result[0]["rule"])
            self.assertNotIn("PRIVATE_DETAIL", json.dumps(result))

    def test_nonconcept_script_is_flagged(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "generate.py").write_text("print('not executed')")
            self.assertEqual("unexpected_public_file", guard.scan_worktree(root)[0]["rule"])

    def test_agent_instructions_are_private_even_without_sensitive_words(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "AGENTS.md").write_text("project guidance")
            result = guard.scan_worktree(root)
            self.assertEqual("unexpected_public_file", result[0]["rule"])

    def test_private_instruction_names_are_allowed_only_as_ignore_entries(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / ".gitignore").write_text("AGENTS.md\nCLAUDE.md\nCLAUDE.local.md\n")
            self.assertEqual([], guard.scan_worktree(root))

    def test_ignore_metadata_still_rejects_private_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / ".gitignore").write_text("/home/example/project")
            self.assertTrue(guard.scan_worktree(root))

    def test_external_symlink_is_not_followed(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "Concepts.md").symlink_to("/path/which/does/not/exist")
            self.assertEqual("symlink", guard.scan_worktree(root)[0]["rule"])


if __name__ == "__main__":
    unittest.main()
