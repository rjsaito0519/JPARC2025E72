"""Read-only dependency impact evaluation for E72 provenance records."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


def visited_order(deps: dict[str, list[str]]) -> list[str]:
    """Return dependencies before their consumers."""
    ordered: list[str] = []
    seen: set[str] = set()
    def visit(node: str) -> None:
        if node in seen:
            return
        for parent in deps[node]:
            visit(parent)
        seen.add(node)
        ordered.append(node)
    for node in deps:
        visit(node)
    return ordered


def evaluate(document: dict) -> dict:
    """Validate a dependency graph and report recursive impact and usability.

    Input nodes map IDs to records with ``depends_on`` and optional ``binary_hash``.
    Changes are records ``{"node": ID, "kind": "upstream"|"binary"}``.
    A human decision can clear a review only with ``status: accepted`` and a reason.
    """
    if not isinstance(document, dict) or not isinstance(document.get("nodes"), dict):
        raise ValueError("nodes must be an object")
    nodes = document["nodes"]
    if not nodes or any(not isinstance(k, str) or not k for k in nodes):
        raise ValueError("nodes must contain non-empty string IDs")
    deps: dict[str, list[str]] = {}
    for node, record in nodes.items():
        if not isinstance(record, dict) or not isinstance(record.get("depends_on", []), list):
            raise ValueError(f"invalid depends_on for {node}")
        deps[node] = record.get("depends_on", [])
        if any(not isinstance(parent, str) or parent not in nodes for parent in deps[node]):
            raise ValueError(f"unknown dependency for {node}")
        if len(set(deps[node])) != len(deps[node]):
            raise ValueError(f"duplicate dependency for {node}")

    visiting, visited = set(), set()
    def visit(node: str) -> None:
        if node in visiting:
            raise ValueError("dependency cycle detected")
        if node in visited:
            return
        visiting.add(node)
        for parent in deps[node]:
            visit(parent)
        visiting.remove(node)
        visited.add(node)
    for node in nodes:
        visit(node)

    changes = document.get("changes", [])
    if not isinstance(changes, list):
        raise ValueError("changes must be an array")
    direct: dict[str, str] = {}
    for change in changes:
        if (not isinstance(change, dict) or change.get("node") not in nodes
                or change.get("kind") not in {"upstream", "binary"}):
            raise ValueError("each change needs a known node and kind upstream or binary")
        node, kind = change["node"], change["kind"]
        if kind == "binary" and ("old_hash" not in change or "new_hash" not in change
                                  or change["old_hash"] == change["new_hash"]):
            raise ValueError("binary changes require distinct old_hash and new_hash values")
        if node in direct and direct[node] != kind:
            raise ValueError(f"conflicting change kinds for {node}")
        direct[node] = kind

    reverse = {node: [] for node in nodes}
    for node, parents in deps.items():
        for parent in parents:
            reverse[parent].append(node)
    impacted: dict[str, str] = {}
    for node, kind in direct.items():
        impacted[node] = "REVIEW_REQUIRED" if kind == "binary" else "STALE"
        stack = list(reverse[node])
        while stack:
            child = stack.pop()
            if child not in impacted:
                impacted[child] = "STALE"
                stack.extend(reverse[child])
    decisions = document.get("decisions", {})
    if not isinstance(decisions, dict):
        raise ValueError("decisions must be an object")
    for node, decision in decisions.items():
        if node not in nodes or not isinstance(decision, dict):
            raise ValueError("decision references unknown node or is invalid")
        if node in impacted and (decision.get("status") != "accepted" or
                                 not isinstance(decision.get("reason"), str) or not decision["reason"].strip()):
            raise ValueError(f"decision for {node} requires accepted status and a reason")
        if node in impacted:
            impacted[node] = "ACCEPTED"
    rows = {}
    for node in visited_order(deps):
        status = impacted.get(node, "UNCHANGED")
        usable = status in {"UNCHANGED", "ACCEPTED"} and all(rows[parent]["formally_usable"] for parent in deps[node])
        rows[node] = {"status": status, "formally_usable": usable}
    changed = bool(impacted)
    return {"schema": 1, "read_only": True, "impact": "affected" if changed else "none",
            "nodes": rows}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Evaluate E72 dependency impact from JSON (read only)")
    parser.add_argument("input", help="JSON file, or - for stdin")
    args = parser.parse_args(argv)
    try:
        text = sys.stdin.read() if args.input == "-" else Path(args.input).read_text(encoding="utf-8")
        print(json.dumps(evaluate(json.loads(text)), ensure_ascii=False, indent=2))
        return 0
    except (OSError, json.JSONDecodeError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
