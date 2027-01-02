"""Fixture-only tests for append-only E72 provenance history."""
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import tempfile
import unittest

from python.e72.provenance.history import append_event, read_events


class HistoryTests(unittest.TestCase):
    def setUp(self):
        parent = Path(os.environ["TMPDIR"]).resolve(strict=True)
        self.temp = tempfile.TemporaryDirectory(dir=parent)
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.base.chmod(0o750)
        self.history = self.base / "history"

    def test_append_read_and_permissions(self):
        original = {"id": 1, "nested": {"v": [1, "二"]}}
        first = append_event(self.history, original)
        second = append_event(self.history, {"id": 1})
        self.assertNotEqual(first, second)
        self.assertEqual([original, {"id": 1}], read_events(self.history))
        self.assertEqual(0o2750, self.history.stat().st_mode & 0o7777)
        self.assertEqual(0o640, first.stat().st_mode & 0o777)
        self.assertEqual(original, json.loads(first.read_text(encoding="utf-8")))

    def test_concurrent_appends_are_complete_and_unique(self):
        records = [{"worker": i, "payload": [i] * 20} for i in range(80)]
        with ThreadPoolExecutor(max_workers=8) as pool:
            paths = list(pool.map(lambda event: append_event(self.history, event), records))
        self.assertEqual(80, len(set(paths)))
        self.assertEqual({json.dumps(x, sort_keys=True) for x in records},
                         {json.dumps(x, sort_keys=True) for x in read_events(self.history)})

    def test_invalid_event_and_symlink_directory_rejected(self):
        with self.assertRaises(TypeError):
            append_event(self.history, [1])
        outside = self.base / "outside"
        outside.mkdir(mode=0o750)
        link = self.base / "linked"
        link.symlink_to(outside, target_is_directory=True)
        with self.assertRaises(OSError):
            append_event(link, {"x": 1})
        self.assertEqual([], list(outside.iterdir()))

    def test_json_serialization_failure_leaves_no_record(self):
        with self.assertRaises(ValueError):
            append_event(self.history, {"bad": float("nan")})
        self.assertFalse(self.history.exists())


if __name__ == "__main__":
    unittest.main()
