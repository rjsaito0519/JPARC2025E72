"""Fixture-only regression tests for E72 dependency impact."""
from pathlib import Path
import json
import os
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO

from python.e72.provenance.dependencies import evaluate, main


class DependencyImpactTests(unittest.TestCase):
    def setUp(self):
        parent = Path(os.environ["TMPDIR"]).resolve(strict=True)
        self.temp = tempfile.TemporaryDirectory(dir=parent)
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.base.chmod(0o750)
        self.input = self.base / "input.json"

    def graph(self, **extra):
        data = {"nodes": {"source": {"depends_on": []}, "fit": {"depends_on": ["source"]},
                          "report": {"depends_on": ["fit"]}, "other": {"depends_on": []}}, **extra}
        self.input.write_text(json.dumps(data), encoding="utf-8")
        self.input.chmod(0o640)
        return data

    def test_upstream_change_marks_recursive_dependents_stale(self):
        result = evaluate(self.graph(changes=[{"node": "source", "kind": "upstream"}]))
        self.assertEqual("affected", result["impact"])
        self.assertEqual("STALE", result["nodes"]["fit"]["status"])
        self.assertFalse(result["nodes"]["report"]["formally_usable"])
        self.assertEqual("UNCHANGED", result["nodes"]["other"]["status"])

    def test_binary_hash_change_requires_reasoned_human_decision(self):
        result = evaluate(self.graph(changes=[{"node": "fit", "kind": "binary", "old_hash": "a", "new_hash": "b"}]))
        self.assertEqual("REVIEW_REQUIRED", result["nodes"]["fit"]["status"])
        self.assertEqual("STALE", result["nodes"]["report"]["status"])
        with self.assertRaisesRegex(ValueError, "requires accepted status and a reason"):
            evaluate(self.graph(changes=[{"node": "fit", "kind": "binary", "old_hash": "a", "new_hash": "b"}],
                                decisions={"fit": {"status": "accepted", "reason": "   "}}))
        result = evaluate(self.graph(changes=[{"node": "fit", "kind": "binary", "old_hash": "a", "new_hash": "b"}],
                                     decisions={"fit": {"status": "accepted", "reason": "reviewed"}}))
        self.assertTrue(result["nodes"]["fit"]["formally_usable"])
        self.assertFalse(result["nodes"]["report"]["formally_usable"])
        blocked = evaluate(self.graph(changes=[{"node": "fit", "kind": "binary", "old_hash": "a", "new_hash": "b"}],
                                      decisions={"report": {"status": "accepted", "reason": "reviewed"}}))
        self.assertFalse(blocked["nodes"]["report"]["formally_usable"])

    def test_no_impact_and_invalid_graph_rejected(self):
        self.assertEqual("none", evaluate(self.graph())["impact"])
        with self.assertRaisesRegex(ValueError, "unknown dependency"):
            evaluate({"nodes": {"x": {"depends_on": ["missing"]}}})
        with self.assertRaisesRegex(ValueError, "cycle"):
            evaluate({"nodes": {"x": {"depends_on": ["y"]}, "y": {"depends_on": ["x"]}}})

    def test_json_cli_is_read_only(self):
        self.graph(changes=[{"node": "source", "kind": "upstream"}])
        before = self.input.read_bytes()
        output = StringIO()
        with redirect_stdout(output):
            self.assertEqual(0, main([str(self.input)]))
        self.assertIn('"read_only": true', output.getvalue())
        self.assertEqual(before, self.input.read_bytes())


if __name__ == "__main__":
    unittest.main()
