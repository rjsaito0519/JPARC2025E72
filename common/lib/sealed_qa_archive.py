"""Archive approved chamber QA PDFs and validate their original paths."""
import grp
import json
import os
from pathlib import Path
import stat

from . import dc_qa_slack, final_qa_index, hodo_fit_pdf_archive, qa_session


def _settings():
    path = Path.home() / ".private" / "sealed-qa-archive.json"
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return {}


def _archive_base(settings):
    base = Path(settings["directory"])
    if not base.is_absolute() or base.is_symlink():
        raise ValueError("sealed QA archive needs an existing absolute directory")
    base = base.resolve(strict=True)
    gid = grp.getgrnam(settings["group"]).gr_gid
    hodo_fit_pdf_archive._require_mode(base, gid, 0o750, stat.S_ISDIR)
    return base, gid


def _dc_pdf_name(run, meta):
    if (meta.get("family") != "dc" or meta.get("mode") not in dc_qa_slack.MODES
            or meta.get("particle") not in ("kaon", "pion") or meta.get("all")
            or type(meta.get("bcin")) is not bool):
        return None
    return dc_qa_slack.pdf_name(
        int(run), "1" if meta["bcin"] else "2", meta["mode"], meta["particle"] == "kaon",
    )


def _relative(run, exec_id, filename, layout):
    path = Path(f"run{int(run):05d}") / "qa_manifests" / exec_id / filename
    if layout == "archive":
        return Path("sealed_qa") / path
    if layout == "calib":
        return path
    raise ValueError(f"unknown sealed QA layout: {layout}")


def matches_archived_dc_pdf(run, exec_id, meta, path, seal_root):
    if (path.name != _dc_pdf_name(run, meta) or not path.is_symlink()
            or path.parent.resolve() != seal_root):
        return False
    try:
        settings = _settings()
        base, gid = _archive_base(settings)
        expected = base / _relative(run, exec_id, path.name, settings.get("layout", "archive"))
        link = path.readlink()
        if link != expected and settings.get("legacy_directory"):
            old_base, _ = _archive_base({**settings, "directory": settings["legacy_directory"]})
            expected = old_base / _relative(run, exec_id, path.name, "archive")
        if link != expected or path.resolve(strict=True) != expected:
            return False
        hodo_fit_pdf_archive._require_mode(expected, gid, 0o640, stat.S_ISREG)
    except (KeyError, OSError, TypeError, ValueError):
        return False
    return True


def archive_approved_dc_pdfs(run, lane, subject):
    """Archive the exact PDFs signed off by a human in a configured chamber."""
    if lane not in ("bcin", "bcout"):
        return 0
    settings = _settings()
    if lane not in settings.get("archive_on_approval", ()):
        return 0
    from . import qa_delivery

    base, gid = _archive_base(settings)
    count = 0
    for pdf in final_qa_index.index_from_subject(run, subject)["pdfs"]:
        if (pdf["family"], pdf["chamber"]) != ("dc", lane):
            continue
        ok, message, manifest, paths = qa_delivery.manifest_for_resend(run, pdf["exec_id"])
        if not ok:
            raise ValueError(message)
        source = Path(pdf["path"])
        if (source not in paths or source.name != _dc_pdf_name(run, manifest["meta"])
                or qa_session.file_sha256(source) != pdf["sha"]):
            raise ValueError(f"QA PDF does not match the approved subject: {source.name}")
        relative = _relative(run, pdf["exec_id"], source.name, settings.get("layout", "archive"))
        target = base / relative
        if os.path.lexists(target):
            hodo_fit_pdf_archive._require_mode(target, gid, 0o640, stat.S_ISREG)
            if qa_session.file_sha256(source, n=64) != qa_session.file_sha256(target, n=64):
                raise ValueError(f"existing QA archive PDF differs: {target.name}")
        count += hodo_fit_pdf_archive._place_pdf(source, base, relative, gid, pdf["sha"])
    return count
