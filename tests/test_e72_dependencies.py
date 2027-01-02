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
    def graph(self, **extra):
        return {"nodes": {"source": {"depends_on": []}, "fit": {"depends_on": ["source"]},
                          "report": {"depends_on": ["fit"]}, "other": {"depends_on": []}}, **extra}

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
        import getpass

        tmp = os.environ.get("TMPDIR")
        if not tmp:
            self.skipTest("requires a dedicated KEK personal TMPDIR")
        self.assertTrue(Path(tmp).is_absolute())
        parent = Path(tmp).resolve(strict=True)
        allowed = (Path("/group/had/sks/Users") / getpass.getuser() / "tmp").resolve(strict=True)
        self.assertIn(allowed, parent.parents)
        info = parent.stat()
        self.assertEqual(info.st_uid, os.getuid())
        self.assertEqual(info.st_gid, allowed.stat().st_gid)
        self.assertEqual(info.st_mode & 0o777, 0o750)
        self.addCleanup(os.umask, os.umask(0o027))
        data = self.graph(changes=[{"node": "source", "kind": "upstream"}])
        with tempfile.TemporaryDirectory(dir=parent) as tmpdir:
            base = Path(tmpdir)
            base.chmod(0o2750)
            source = base / "input.json"
            source.write_text(json.dumps(data), encoding="utf-8")
            source.chmod(0o640)
            before = source.read_bytes()
            output = StringIO()
            with redirect_stdout(output):
                self.assertEqual(0, main([str(source)]))
            self.assertIn('"read_only": true', output.getvalue())
            self.assertEqual(before, source.read_bytes())
            self.assertEqual([source], list(base.iterdir()))


class BinaryDecisionTests(unittest.TestCase):
    def test_binary_review_cannot_clear_an_upstream_change(self):
        changes = [{"node": "input", "kind": "upstream"},
                   {"node": "fit", "kind": "binary", "old_hash": "a", "new_hash": "b"}]
        nodes = {"input": {}, "fit": {"depends_on": ["input"]}, "other": {},
                 "beam": {"depends_on": ["other", "fit"]}, "dst": {"depends_on": ["beam"]}}
        decisions = {node: {"status": "accepted", "reason": "binary reviewed"}
                     for node in ("input", "fit", "beam", "dst")}
        for order in (changes, changes[::-1]):
            rows = evaluate({"nodes": nodes, "changes": order, "decisions": decisions})["nodes"]
            for node in decisions:
                self.assertEqual({"status": "STALE", "formally_usable": False}, rows[node])
            self.assertTrue(rows["other"]["formally_usable"])

    def test_plan_orders_rebuilds_and_keeps_binary_review_separate(self):
        import subprocess
        import sys

        document = {"nodes": {"dst": {"depends_on": ["beam"]}, "unrelated": {},
                              "beam": {"depends_on": ["input", "fit"]}, "fit": {}, "input": {}},
                    "changes": [{"node": "input", "kind": "upstream"},
                                {"node": "fit", "kind": "binary", "old_hash": "a", "new_hash": "b"}]}

        def invoke(*options):
            cli = Path(__file__).resolve().parents[1] / "bin/e72-impact"
            result = subprocess.run([sys.executable, "-I", "-S", str(cli), *options, "-"],
                                    cwd=cli.parent, text=True, input=json.dumps(document),
                                    capture_output=True, timeout=15)
            self.assertEqual(result.returncode, 0, result.stderr)
            return json.loads(result.stdout)

        baseline = invoke()
        self.assertNotIn("rebuild_plan", baseline)
        report = invoke("--rebuild-plan")
        self.assertEqual(report, invoke("--dry-run"))
        plan = report.pop("rebuild_plan")
        self.assertEqual(baseline, report)
        self.assertTrue(plan["dry_run"])
        self.assertEqual(plan["steps"], [
            {"node": "input", "action": "rebuild", "blocked_by": []},
            {"node": "fit", "action": "review_binary", "blocked_by": []},
            {"node": "beam", "action": "rebuild", "blocked_by": ["input", "fit"]},
            {"node": "dst", "action": "rebuild", "blocked_by": ["beam"]},
        ])
        document["changes"] = []
        self.assertEqual([], invoke("--dry-run")["rebuild_plan"]["steps"])

    def test_ambiguous_binary_changes_and_mismatched_reviews_are_invalid(self):
        change = dict(node="fit", kind="binary", old_hash="a", new_hash="b")
        decision = dict(status="accepted", reason="reviewed", old_hash="a", new_hash="b")

        def check(changes, review):
            return evaluate(dict(nodes={"fit": {}}, changes=changes, decisions={"fit": review}))

        self.assertTrue(check([change, change], decision)["nodes"]["fit"]["formally_usable"])
        for value in (None, "", " ", " b", 1, ["b"]):
            with self.subTest(value=value), self.assertRaises(ValueError):
                check([dict(change, new_hash=value)], dict(status="accepted", reason="reviewed"))
        with self.assertRaisesRegex(ValueError, "conflicting binary changes"):
            check([change, dict(change, new_hash="c")], decision)
        for review in (dict(decision, new_hash="c"), dict(decision, old_hash="x"),
                       dict(status="accepted", reason="reviewed", old_hash="a")):
            with self.subTest(review=review), self.assertRaisesRegex(ValueError, "does not match"):
                check([change], review)

    def test_binary_scope_includes_shared_and_reviewed_consumers_once(self):
        from unittest.mock import patch

        change = dict(node="fit", kind="binary", old_hash="a", new_hash="b")
        document = {"nodes": {"fit": {}, "left": {"depends_on": ["fit"]},
                              "right": {"depends_on": ["fit"]}, "other": {},
                              "dst": {"depends_on": ["left", "right"]}},
                    "changes": [change, change, dict(change, node="left")],
                    "decisions": {"fit": dict(status="accepted", reason="verified", old_hash="a", new_hash="b"),
                                  "left": dict(status="accepted", reason="legacy")}}
        output = StringIO()
        with patch("sys.stdin", StringIO(json.dumps(document))), redirect_stdout(output):
            self.assertEqual(0, main(["--dry-run", "-"]))
        plan = json.loads(output.getvalue())["rebuild_plan"]
        fit, left = plan["binary_changes"]
        self.assertEqual(fit["consumers"], ["left", "right", "dst"])
        self.assertEqual(left["consumers"], ["dst"])
        self.assertTrue(fit["decision_hashes_matched"])
        self.assertFalse(left["decision_hashes_matched"])
        self.assertEqual([step["node"] for step in plan["steps"]], ["right", "dst"])

    def test_mixed_binary_decisions_via_stdin(self):
        from unittest.mock import patch

        document = {
            "nodes": {"fit": {}, "other": {}, "qa": {"depends_on": ["fit"]},
                      "dst": {"depends_on": ["qa"]}},
            "changes": [{"node": node, "kind": "binary", "old_hash": "a", "new_hash": "b"}
                        for node in ("fit", "other")],
            "decisions": {"fit": {"status": "rejected", "reason": "regression"},
                          "other": {"status": "accepted", "reason": "validated"}},
        }
        output = StringIO()
        with patch("sys.stdin", StringIO(json.dumps(document))), redirect_stdout(output):
            self.assertEqual(0, main(["-"]))
        report = json.loads(output.getvalue())
        self.assertTrue(report["read_only"])
        for node in ("fit", "qa", "dst"):
            self.assertEqual({"status": "STALE", "formally_usable": False}, report["nodes"][node])
        self.assertTrue(report["nodes"]["other"]["formally_usable"])
        document["decisions"]["qa"] = {"status": "accepted", "reason": "local review"}
        self.assertFalse(evaluate(document)["nodes"]["qa"]["formally_usable"])

    def test_rejection_needs_a_changed_binary_and_reason(self):
        for reason, changes in ((" ", [{"node": "fit", "kind": "binary", "old_hash": "a", "new_hash": "b"}]),
                                ("reviewed", []), ("reviewed", [{"node": "fit", "kind": "upstream"}])):
            with self.subTest(reason=reason, changes=changes), self.assertRaises(ValueError):
                evaluate({"nodes": {"fit": {}}, "changes": changes,
                          "decisions": {"fit": {"status": "rejected", "reason": reason}}})


if __name__ == "__main__":
    unittest.main()
