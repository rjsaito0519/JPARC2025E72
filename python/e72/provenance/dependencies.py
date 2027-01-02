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
    binary_pairs = {}
    for change in changes:
        if (not isinstance(change, dict) or change.get("node") not in nodes
                or change.get("kind") not in {"upstream", "binary"}):
            raise ValueError("each change needs a known node and kind upstream or binary")
        node, kind = change["node"], change["kind"]
        if kind == "binary":
            pair = (change.get("old_hash"), change.get("new_hash"))
            if (any(not isinstance(v, str) or not v.strip() or v != v.strip() for v in pair)
                    or pair[0] == pair[1]):
                raise ValueError("binary changes require distinct old_hash and new_hash values")
            if binary_pairs.setdefault(node, pair) != pair:
                raise ValueError(f"conflicting binary changes for {node}")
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
        if "old_hash" in decision or "new_hash" in decision:
            if binary_pairs.get(node) != (decision.get("old_hash"), decision.get("new_hash")):
                raise ValueError(f"binary decision does not match the change for {node}")
        if decision.get("status") == "rejected":
            reason = decision.get("reason")
            if direct.get(node) != "binary" or not isinstance(reason, str) or not reason.strip():
                raise ValueError(f"rejection for {node} requires a binary change and a reason")
            impacted[node] = "STALE"
            continue
        if node in impacted and (decision.get("status") != "accepted" or
                                 not isinstance(decision.get("reason"), str) or not decision["reason"].strip()):
            raise ValueError(f"decision for {node} requires accepted status and a reason")
        if node in impacted:
            impacted[node] = "ACCEPTED"
    rows = {}
    rebuild = set()
    for node in visited_order(deps):
        status = impacted.get(node, "UNCHANGED")
        # A binary review cannot clear a changed input or its consumers.
        if direct.get(node) == "upstream" or any(parent in rebuild for parent in deps[node]):
            rebuild.add(node)
            status = "STALE"
        usable = status in {"UNCHANGED", "ACCEPTED"} and all(rows[parent]["formally_usable"] for parent in deps[node])
        rows[node] = {"status": status, "formally_usable": usable}
    changed = bool(impacted)
    return {"schema": 1, "read_only": True, "impact": "affected" if changed else "none",
            "nodes": rows}


def _binary_impact(document, rows):
    """Summarize validated changes, including consumers already reviewed."""
    changes = {c["node"]: c for c in document.get("changes", []) if c["kind"] == "binary"}
    if not changes:
        return []
    decisions = document.get("decisions", {})
    reviews = {}
    sources = {}
    for node, row in rows.items():
        upstream = set()
        for parent in document["nodes"][node].get("depends_on", []):
            upstream.update(sources[parent])
        for source in upstream:
            reviews[source]["consumers"].append(node)
        if node in changes:
            change = changes[node]
            decision = decisions.get(node, {})
            reviews[node] = {"node": node, "old_hash": change["old_hash"], "new_hash": change["new_hash"],
                             "decision": decision.get("status"), "decision_hashes_matched": "old_hash" in decision,
                             "status": row["status"], "consumers": []}
            upstream.add(node)
        sources[node] = upstream
    return list(reviews.values())


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Evaluate E72 dependency impact from JSON (read only)")
    parser.add_argument("input", help="JSON file, or - for stdin")
    parser.add_argument("--rebuild-plan", "--dry-run", action="store_true",
                        help="show affected nodes in dependency order without submitting jobs")
    args = parser.parse_args(argv)
    try:
        text = sys.stdin.read() if args.input == "-" else Path(args.input).read_text(encoding="utf-8")
        document = json.loads(text)
        report = evaluate(document)
        if args.rebuild_plan:
            rows = report["nodes"]
            steps = []
            for node, row in rows.items():
                if row["formally_usable"]:
                    continue
                parents = document["nodes"][node].get("depends_on", [])
                blocked = [p for p in parents if not rows[p]["formally_usable"]]
                action = {"STALE": "rebuild", "REVIEW_REQUIRED": "review_binary",
                          "ACCEPTED": "recheck", "UNCHANGED": "recheck"}[row["status"]]
                steps.append({"node": node, "action": action, "blocked_by": blocked})
            report["rebuild_plan"] = {"dry_run": True, "steps": steps,
                                      "binary_changes": _binary_impact(document, rows)}
        print(json.dumps(report, ensure_ascii=False, indent=2))
        return 0
    except (OSError, json.JSONDecodeError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
