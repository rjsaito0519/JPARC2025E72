"""Build digest-bound E72 promotion evidence from explicit inputs."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import tempfile

import yaml

from .promotion import PromotionError, evidence_digest
from ..decode.coverage import check_coverage
from ..provenance.dependencies import evaluate


def _read_json(path: Path) -> dict:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise PromotionError(f"cannot read JSON evidence: {path}") from exc
    if not isinstance(value, dict):
        raise PromotionError("JSON evidence must be an object")
    return value


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def build_candidate(runlist_path: Path, evidence_path: Path) -> dict:
    """Validate a runlist against explicit, already-produced promotion evidence."""
    try:
        runlist_path = runlist_path.resolve(strict=True)
        runlist = yaml.safe_load(runlist_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, yaml.YAMLError) as exc:
        raise PromotionError("cannot read effective YAML runlist") from exc
    evidence = _read_json(evidence_path)
    component = evidence.get("component")
    candidate = evidence.get("candidate")
    adopted = evidence.get("adopted")
    if not isinstance(candidate, dict) or not isinstance(adopted, dict):
        raise PromotionError("candidate and adopted evidence must both be supplied explicitly")
    run = candidate.get("run")
    entries = runlist.get("RUN") if isinstance(runlist, dict) else None
    if not isinstance(entries, dict):
        raise PromotionError("runlist must contain a RUN mapping")
    matches = []
    for key, entry in entries.items():
        if not isinstance(entry, dict):
            continue
        try:
            number = int(entry.get("run", key))
        except (TypeError, ValueError):
            continue
        if number == run:
            matches.append(entry)
    if len(matches) != 1:
        raise PromotionError("runlist must contain exactly one entry for candidate.run")
    root_path = candidate.get("root_path")
    if not isinstance(root_path, str) or not root_path:
        raise PromotionError("candidate.root_path is required")
    configured_root = matches[0].get("root")
    configured_root = Path(str(configured_root)).expanduser()
    if not configured_root.is_absolute():
        configured_root = runlist_path.parent / configured_root
    if configured_root.resolve(strict=False) != Path(root_path).resolve(strict=False):
        raise PromotionError("candidate ROOT path does not match the runlist")
    root = Path(root_path)
    if root.is_symlink() or not root.is_file():
        raise PromotionError("candidate ROOT must be an existing regular file")
    root_hash = _sha256(root)
    supplied_hash = candidate.get("root_sha256")
    if supplied_hash is not None and supplied_hash != root_hash:
        raise PromotionError("candidate ROOT SHA-256 does not match the supplied evidence")
    artifacts = candidate.get("artifacts")
    if not isinstance(artifacts, dict):
        raise PromotionError("candidate.artifacts with explicit conf path is required")
    conf_binding = artifacts.get("conf")
    if not isinstance(conf_binding, dict) or not isinstance(conf_binding.get("path"), str) or not conf_binding["path"]:
        raise PromotionError("candidate.artifacts.conf.path is required")
    conf_path = Path(conf_binding["path"]).expanduser()
    if conf_path.is_symlink() or not conf_path.is_file():
        raise PromotionError("candidate conf evidence must be an existing regular file")
    conf_path = conf_path.resolve(strict=True)
    conf_hash = _sha256(conf_path)
    if conf_binding.get("sha256") is not None and conf_binding["sha256"] != conf_hash:
        raise PromotionError("candidate conf SHA-256 does not match supplied evidence")
    yaml_binding = {"path": str(runlist_path), "sha256": _sha256(runlist_path)}
    supplied_yaml = artifacts.get("yaml")
    if supplied_yaml is not None and supplied_yaml != yaml_binding:
        raise PromotionError("candidate YAML binding must match the CLI runlist input and its SHA-256")
    candidate = dict(candidate, root_sha256=root_hash,
                     artifacts={"conf": {"path": str(conf_path), "sha256": conf_hash},
                                "yaml": yaml_binding})
    required_identity = ("run", "particle", "generation", "input_sha256", "conf_sha256",
                         "param_sha256", "binary_sha256", "root_path", "root_sha256")
    for label, record in (("candidate", candidate), ("adopted", adopted)):
        if any(key not in record for key in required_identity):
            raise PromotionError(f"{label} identity evidence is incomplete")
        if not isinstance(record.get("qa"), dict) or record["qa"].get("passed") is not True:
            raise PromotionError(f"{label} QA must explicitly pass")
        try:
            check_coverage(record.get("coverage"))
        except ValueError as exc:
            raise PromotionError(f"{label} coverage evidence is incomplete: {exc}") from exc
    if any(candidate.get(key) != adopted.get(key) for key in required_identity):
        raise PromotionError("candidate and adopted identities must match explicitly")
    if component in {"tpc", "dst", "bcin", "bcout", "d5"} and (candidate.get("machine_check") is not True or adopted.get("machine_check") is not True):
        raise PromotionError("candidate and adopted machine checks must explicitly pass")
    if component in {"hodo", "beam_tracking"}:
        for record in (candidate, adopted):
            approval = record.get("approval")
            if not isinstance(approval, dict) or approval.get("approved") is not True or not str(approval.get("record", "")).strip():
                raise PromotionError("candidate and adopted human approval evidence must be supplied explicitly")
    dependencies = evidence.get("dependencies")
    mapping = dependencies.get("component_nodes") if isinstance(dependencies, dict) else None
    nodes = mapping.get(component) if isinstance(mapping, dict) else None
    try:
        evaluated = evaluate({key: value for key, value in dependencies.items() if key != "component_nodes"})
    except (AttributeError, TypeError, ValueError) as exc:
        raise PromotionError("explicit dependency evidence is missing or invalid") from exc
    if not isinstance(nodes, list) or not nodes or any(
            node not in evaluated["nodes"] or not evaluated["nodes"][node]["formally_usable"]
            for node in nodes):
        raise PromotionError("dependency evidence must explicitly mark the component nodes usable")
    document = {key: value for key, value in evidence.items() if key not in {"candidate", "adopted", "content_sha256"}}
    document.update(schema=1, dry_run=True, component=component,
                    candidate=candidate, adopted=adopted)
    payload = json.dumps(document, ensure_ascii=False, sort_keys=True,
                         separators=(",", ":"), allow_nan=False).encode("utf-8")
    document["content_sha256"] = hashlib.sha256(payload).hexdigest()
    return document


def write_candidate(document: dict, output: Path) -> None:
    """Create a new evidence file without replacing an existing path."""
    output = output.absolute()
    if output.exists() or output.is_symlink():
        raise PromotionError("refusing to replace existing candidate evidence")
    if not output.parent.is_dir():
        raise PromotionError("candidate output directory must already exist")
    fd, raw = tempfile.mkstemp(prefix=f".{output.name}.", suffix=".pending", dir=output.parent)
    temporary = Path(raw)
    try:
        os.fchmod(fd, 0o640)
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            fd = -1
            json.dump(document, stream, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, output, follow_symlinks=False)
    except FileExistsError as exc:
        raise PromotionError("refusing to replace existing candidate evidence") from exc
    finally:
        if fd >= 0:
            os.close(fd)
        temporary.unlink(missing_ok=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build E72 candidate evidence from explicit inputs")
    parser.add_argument("runlist", type=Path, help="effective analyzer YAML runlist")
    parser.add_argument("evidence", type=Path, help="JSON containing explicit candidate/adopted/QA evidence")
    parser.add_argument("--output", required=True, type=Path, help="new candidate JSON path")
    args = parser.parse_args(argv)
    try:
        document = build_candidate(args.runlist, args.evidence)
        write_candidate(document, args.output)
    except (OSError, UnicodeError, PromotionError, ValueError) as exc:
        print(json.dumps({"created": False, "error": str(exc)}, ensure_ascii=False))
        return 2
    print(json.dumps({"created": True, "path": str(args.output.absolute()),
                      "candidate_digest": evidence_digest(document)}, ensure_ascii=False, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
