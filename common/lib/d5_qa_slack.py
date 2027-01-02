"""Post existing D5 QA PDFs to the run's Slack thread (no merge).

Filenames match d5_pos_review / d5_plane_resi_qa:
  d5_pos_review_runXXXXX_{S}.pdf
  d5_plane_resi_qa_runXXXXX_{S}.pdf
"""
from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from . import config
from .local_notify_config import load_slack_config
from . import qa_session, slack_notify

KINDS = ("pos_review", "plane_resi_qa")
_PREFIX = {
    "pos_review": "d5_pos_review",
    "plane_resi_qa": "d5_plane_resi_qa",
}


#_____________________________________________________________________________
def particle_suffix(kaon: bool) -> str:
    return "K" if kaon else "Pi"


#_____________________________________________________________________________
def pdf_name(run: int, kind: str, kaon: bool) -> str:
    if kind not in _PREFIX:
        raise ValueError(f"unsupported kind {kind!r}")
    return f"{_PREFIX[kind]}_run{run:05d}_{particle_suffix(kaon)}.pdf"


#_____________________________________________________________________________
def source_path(run: int, kind: str, *, kaon: bool = False) -> Path:
    if kind not in KINDS:
        raise ValueError(f"unsupported kind {kind!r}")
    base = Path(config.OUTPUT_DIR) / "img" / f"run{run:05d}"
    return base / pdf_name(run, kind, kaon)


#_____________________________________________________________________________
def current_sealed_qa(run: int, kind: str, *, kaon: bool = False):
    """Return the newest sealed D5 QA bound to the current ROOT and geometry."""
    import json

    if kind not in KINDS:
        return None
    suffix = particle_suffix(kaon)
    root = Path(config.DECODE_DIR) / f"run{int(run):05d}" / f"run{int(run):05d}_D5_{suffix}.root"
    geometry = (Path(config.PARAM_DIR) / "DCGEO" / config.SUB_DIR
                / f"DCGeomParam_run{int(run):05d}_{suffix}")
    reference = (Path(config.SCRATCH_DIR) / f"run{int(run):05d}"
                 / f"run{int(run):05d}_D5_{suffix}_bc1reso.root")
    if not root.is_file() or not geometry.is_file():
        return None
    if kind == "pos_review" and not reference.is_file():
        return None
    try:
        token = qa_session.input_token(root)
        reference_token = qa_session.input_token(reference) if kind == "pos_review" else None
        geometry_sha = qa_session.file_sha256(geometry)
    except OSError:
        return None

    directory = qa_session.manifest_dir(int(run))
    candidates = []
    for manifest_path in directory.glob("*.json"):
        try:
            manifest = qa_session.load_manifest(manifest_path)
            meta = manifest.get("meta") or {}
            if (int(manifest.get("run", -1)) != int(run)
                    or manifest.get("exec_id") != manifest_path.stem
                    or meta.get("family") != "d5" or meta.get("mode") != kind
                    or meta.get("particle") != ("kaon" if kaon else "pion")
                    or manifest.get("input_token") != token):
                continue
            if kind == "pos_review":
                recorded_reference = meta.get("reference_token")
                if recorded_reference is not None:
                    if recorded_reference != reference_token:
                        continue
                else:
                    # Legacy manifests did not store the reference ROOT token.
                    # Reuse only when the current reference predates the sealed QA.
                    finished_at = str(manifest.get("finished_at") or "")
                    try:
                        finished = datetime.fromisoformat(
                            finished_at.replace("Z", "+00:00"))
                        if finished.tzinfo is None:
                            finished = finished.replace(tzinfo=timezone.utc)
                        if reference.stat().st_mtime >= finished.timestamp():
                            continue
                    except (ValueError, OSError):
                        continue
            params = [row for row in (manifest.get("params") or [])
                      if isinstance(row, dict)]
            params += [row for row in (manifest.get("params_written") or [])
                       if isinstance(row, dict)]
            if not any(row.get("name") == geometry.name
                       and row.get("sha") == geometry_sha for row in params):
                continue
            ok, _message, paths = qa_session.resolve_sealed_outputs(
                manifest, run=int(run), mode=kind,
                particle="kaon" if kaon else "pion",
            )
            expected = pdf_name(int(run), kind, kaon)
            if not ok or len(paths) != 1 or paths[0].name != expected:
                continue
            candidates.append((str(manifest.get("finished_at") or ""),
                               manifest, paths))
        except (OSError, ValueError, TypeError, KeyError):
            continue
    if not candidates:
        return None
    _finished, manifest, paths = max(candidates, key=lambda item: item[0])
    return manifest, paths


def current_qa_pair(run: int, *, kaon: bool = False) -> bool:
    """Both D5 review PDFs must be sealed against current ROOT and DCGEO."""
    return all(current_sealed_qa(run, kind, kaon=kaon) is not None
               for kind in KINDS)


def pass_metadata(run: int) -> dict[str, int]:
    """Read the active D5 pass so children of existing dispatchers are labelled."""
    path = Path(config.OUTPUT_DIR) / "calib" / f"run{run:05d}" / "lanes/d5/calib_dispatch_state.json"
    try:
        import json
        state = json.loads(path.read_text())
        current = int((state.get("opts") or {}).get("pass", 0))
        maximum = max(int((step.get("opts") or {}).get("pass", 0))
                      for step in (state.get("plan") or {}).get("steps", [])
                      if isinstance(step, dict))
    except (OSError, ValueError, TypeError):
        return {}
    return {"d5_pass": current, "d5_max_passes": maximum} if current > 0 else {}


#_____________________________________________________________________________
def post_d5_qa(
    run: int,
    kind: str,
    *,
    kaon: bool = False,
    config_path: Path | None = None,
    dry_run: bool = False,
    manifest: dict[str, Any] | None = None,
    pdf_path: Path | None = None,
) -> tuple[bool, str]:
    """Post one D5 QA PDF for (run, kind). Missing PDF -> failure (unless dry-run)."""
    if kind not in KINDS:
        return False, f"unsupported kind {kind!r}"
    path = Path(pdf_path) if pdf_path is not None else source_path(run, kind, kaon=kaon)
    if not dry_run and not path.is_file():
        return False, f"missing PDF: {path.name}"

    suffix = particle_suffix(kaon)
    mode_key = f"d5_{kind}"
    metadata = (manifest or {}).get("meta") or pass_metadata(run)
    caption = f"run{run:05d} d5 {kind} ({suffix})"
    if metadata.get("d5_pass"):
        caption += f" — 第{metadata['d5_pass']}周回 / 最大{metadata.get('d5_max_passes', '?')}回"
    if kind == "plane_resi_qa":
        caption += " — 横軸: layer、縦軸: residual / pull（今回の位置補正前）"
    return slack_notify.post_pdf(
        run,
        mode_key,
        path,
        caption,
        particle_suffix=suffix,
        config_path=config_path,
        dry_run=dry_run,
        manifest=manifest,
    )


#_____________________________________________________________________________
def try_post_after_d5(
    run: int,
    kind: str,
    *,
    kaon: bool = False,
    session: dict[str, Any] | None = None,
) -> tuple[bool, str]:
    """Seal QA manifest first (Slack-independent), then best-effort Slack post."""
    manifest = None
    sealed_pdf = None
    if session is not None:
        ok, msg, hashes = qa_session.verify_sources(session)
        if not ok:
            return False, f"QA seal skipped (verify failed): {msg}"
        paths = [Path(p) for p in session["expected"]]
        sealed = qa_session.seal_outputs(session, paths)
        geo = (
            config.PARAM_DIR / "DCGEO" / config.SUB_DIR
            / f"DCGeomParam_run{run:05d}_{particle_suffix(kaon)}"
        )
        qa_session.attach_params(session, [geo], role="written")
        manifest_path = qa_session.write_manifest(
            session, source_hashes=hashes, output_pdfs=sealed,
        )
        manifest = qa_session.load_manifest(manifest_path)
        sealed_pdf = sealed[0]
    _, status = load_slack_config()
    if status in ("missing", "disabled"):
        return True, f"slack skip: {status}"
    return post_d5_qa(
        run, kind, kaon=kaon, dry_run=False, manifest=manifest, pdf_path=sealed_pdf,
    )
