"""Keep approved Hodo round fit PDFs in the configured shared archive."""
import grp
import json
import os
from pathlib import Path
import shutil
import stat
import tempfile
from uuid import uuid4

from . import hodo_group, hodo_hdphc_rounds, qa_session
from .calib_state_io import locked_path


def _require_mode(path, gid, mode, kind):
    info = path.lstat()
    if (not kind(info.st_mode) or info.st_uid != os.getuid()
            or info.st_gid != gid or stat.S_IMODE(info.st_mode) != mode):
        raise ValueError(f"unexpected archive ownership or permissions: {path}")
    return info


def _archive_directory(root, relative, gid):
    directory = root
    for part in relative.parts:
        directory /= part
        try:
            directory.mkdir(mode=0o750)
        except FileExistsError:
            pass
        else:
            os.chown(directory, -1, gid)
            directory.chmod(0o750)
        _require_mode(directory, gid, 0o750, stat.S_ISDIR)
    return directory


def _place_pdf(source, root, relative, gid, expected_sha, *, legacy_root=None):
    before = source.lstat()
    if stat.S_ISLNK(before.st_mode):
        dest = source.resolve(strict=True)
        if not dest.is_relative_to(root) and (legacy_root is None or dest != legacy_root / relative):
            raise ValueError(f"unexpected existing PDF link: {source}")
        _require_mode(dest, gid, 0o640, stat.S_ISREG)
        if qa_session.file_sha256(dest) != expected_sha:
            raise ValueError(f"archived PDF differs from the round journal: {source}")
        return False
    if not stat.S_ISREG(before.st_mode) or before.st_uid != os.getuid() or before.st_nlink != 1:
        raise ValueError(f"unexpected round PDF type or ownership: {source}")
    with source.open("rb") as stream:
        if stream.read(5) != b"%PDF-":
            raise ValueError(f"invalid round PDF: {source}")
    full_sha = qa_session.file_sha256(source, n=64)
    if full_sha[:16] != expected_sha:
        raise ValueError(f"round PDF differs from the journal: {source}")

    # The home directory can be a link to the shared results tree.
    # Replacing an already placed PDF with a link to itself would lose it.
    expected = root / relative
    if source.resolve(strict=True) == expected:
        _require_mode(expected, gid, 0o640, stat.S_ISREG)
        return False

    directory = _archive_directory(root, relative.parent, gid)
    dest = directory / relative.name
    if os.path.lexists(dest):
        _require_mode(dest, gid, 0o640, stat.S_ISREG)
        if qa_session.file_sha256(dest, n=64) != full_sha:
            # A newly approved refit can reuse a former round's filename.
            directory = _archive_directory(root, relative.parent / ".versions" / full_sha, gid)
            dest = directory / relative.name
    if not os.path.lexists(dest):
        with tempfile.TemporaryDirectory(prefix=".staging-", dir=directory) as temporary:
            staged = Path(temporary) / dest.name
            shutil.copy2(source, staged)
            if qa_session.file_sha256(staged, n=64) != full_sha:
                raise ValueError(f"archive copy failed SHA-256 verification: {source}")
            os.chown(staged, -1, gid)
            staged.chmod(0o640)
            with staged.open("rb") as stream:
                os.fsync(stream.fileno())
            os.link(staged, dest)
    _require_mode(dest, gid, 0o640, stat.S_ISREG)
    if qa_session.file_sha256(dest, n=64) != full_sha:
        raise ValueError(f"existing archive PDF has different contents: {dest}")

    link = source.with_name(f".fit-pdf-{uuid4().hex}")
    link.symlink_to(dest)
    try:
        current = source.lstat()
        if (current.st_dev, current.st_ino, current.st_size, current.st_mtime_ns) != (
                before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns):
            raise ValueError(f"round PDF changed while archiving: {source}")
        os.replace(link, source)
    finally:
        link.unlink(missing_ok=True)
    return True


def archive_approved_group(run, state, subject_sha):
    """Archive only recorded fit PDFs from this human HDPHC approval."""
    opts = state.get("opts") or {}
    if state.get("step") != "hodo_hdphc_adopt" or not opts.get("group_config"):
        return 0
    settings_path = Path.home() / ".private" / "hodo-fit-pdf-archive.json"
    if not settings_path.exists():
        return 0
    settings = json.loads(settings_path.read_text(encoding="utf-8"))
    root = Path(settings["directory"])
    if not root.is_absolute() or root.is_symlink():
        raise ValueError("the fit PDF archive must be an existing absolute directory")
    root = root.resolve(strict=True)
    gid = grp.getgrnam(settings["group"]).gr_gid
    _require_mode(root, gid, 0o750, stat.S_ISDIR)
    legacy_root = None
    if settings.get("legacy_directory"):
        legacy_root = Path(settings["legacy_directory"]).resolve(strict=True)
        _require_mode(legacy_root, gid, 0o750, stat.S_ISDIR)

    group = hodo_group.load_group(opts["group_config"])
    if not group or int(group["representative_run"]) != int(run):
        return 0
    name = group["name"]
    rounds = hodo_group.group_dir(name) / "hdphc_rounds"
    count = 0
    with locked_path(hodo_group.status_path(name)):
        status = hodo_group.load_status(name)
        if (status.get("status") != "approved" or status.get("stage") != "hdphc_adopt"
                or (status.get("approval") or {}).get("subject_sha") != subject_sha):
            raise ValueError(f"Hodo approval changed before archiving: {name}")
        for entry in hodo_hdphc_rounds.load_journal(run, path=rounds / "journal.jsonl"):
            if entry["round"] < 1 or entry.get("qa_kind") not in (None, "fit"):
                continue
            qa = rounds / f"round_{entry['round']:02d}" / "qa"
            for pdf in entry.get("qa_files", []):
                if pdf.get("missing"):
                    continue
                source = Path(pdf["path"])
                if source.parent != qa or source.name != pdf["name"] or source.suffix != ".pdf":
                    continue
                if qa.resolve() != rounds.parent.parent.resolve() / qa.relative_to(rounds.parent.parent):
                    raise ValueError(f"unexpected round PDF directory link: {qa}")
                relative = Path("hodo_groups") / name / source.relative_to(rounds.parent)
                count += _place_pdf(source, root, relative, gid, pdf["sha"], legacy_root=legacy_root)
    return count
