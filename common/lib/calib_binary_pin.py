"""Pin analyzer executables for the lifetime of one native calibration execution."""
from __future__ import annotations

import fcntl
import hashlib
import json
import os
import re
import stat
import struct
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import Any

from . import calib_recovery, calib_state_io, config

_SCHEMA = 1
_SAFE_ID = re.compile(r"^[A-Za-z0-9_-]{1,128}$")
_CHUNK = 1024 * 1024


def _signature(info: os.stat_result) -> tuple[int, int, int, int, int, int]:
    return (
        info.st_dev,
        info.st_ino,
        info.st_mode,
        info.st_size,
        info.st_mtime_ns,
        info.st_ctime_ns,
    )


def _identity() -> dict[str, Any] | None:
    ctx = calib_recovery.assert_current()
    if ctx is None:
        return None
    try:
        run = int(ctx["run"])
        lane = str(ctx["lane"])
        generation = str(ctx["generation"])
        execution_id = str(ctx["execution_id"])
    except (KeyError, TypeError, ValueError) as error:
        raise RuntimeError("Incomplete native calibration execution identity") from error
    if run < 1 or lane not in calib_recovery.LANES:
        raise RuntimeError("Invalid native calibration execution identity")
    if not _SAFE_ID.fullmatch(generation) or not _SAFE_ID.fullmatch(execution_id):
        raise RuntimeError("Unsafe native calibration execution identity")
    return {
        "run": run,
        "lane": lane,
        "generation": generation,
        "execution_id": execution_id,
    }


def _absolute_source(requested: str) -> Path:
    path = Path(requested).expanduser()
    if not path.is_absolute():
        path = Path(config.ANALYZER_DIR) / path
    return Path(os.path.abspath(path))


def _paths(identity: dict[str, Any], requested: str, source: Path):
    root = Path(config.OUTPUT_DIR) / "calib" / "binary_pins"
    key = hashlib.sha256((requested + "\0" + str(source)).encode()).hexdigest()[:24]
    binding = (
        root / "bindings" / f"run{identity['run']:05d}" / identity["lane"]
        / identity["generation"] / identity["execution_id"]
        / f"{key}.{source.name}.json"
    )
    return root, binding


@contextmanager
def _exclusive_lock(path: Path):
    calib_state_io.ensure_runtime_directory(path.parent)
    with path.open("a+b") as stream:
        fcntl.flock(stream.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(stream.fileno(), fcntl.LOCK_UN)


def _read_binding(path: Path, identity: dict[str, Any], requested: str,
                  source: Path) -> str | None:
    if not path.exists():
        return None
    try:
        if not stat.S_ISREG(path.lstat().st_mode):
            raise RuntimeError(f"Executable binding is not a regular file: {path}")
        record = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise RuntimeError(f"Unreadable executable binding: {path}") from error
    expected_identity = {
        key: identity[key] for key in ("run", "lane", "generation", "execution_id")
    }
    if (record.get("schema") != _SCHEMA
            or record.get("identity") != expected_identity
            or record.get("requested_bin") != requested
            or record.get("original_path") != str(source)):
        raise RuntimeError(f"Executable binding identity mismatch: {path}")
    sha = record.get("sha256")
    source_mode = record.get("source_mode")
    pinned_mode = record.get("pinned_mode")
    if (not isinstance(sha, str) or not re.fullmatch(r"[0-9a-f]{64}", sha)
            or not isinstance(source_mode, int) or not isinstance(pinned_mode, int)):
        raise RuntimeError(f"Invalid executable binding record: {path}")
    expected_blob = (
        Path(config.OUTPUT_DIR) / "calib" / "binary_pins" / "cache"
        / sha[:2] / sha / f"{pinned_mode:04o}" / source.name
    )
    if record.get("pinned_path") != str(expected_blob):
        raise RuntimeError(f"Executable binding cache path mismatch: {path}")
    _verify_blob(expected_blob, sha, pinned_mode)
    calib_recovery.assert_current()
    return str(expected_blob)


def _validate_executable_format(path: Path) -> None:
    """Reject empty and incomplete native ELF files before making a binding."""
    try:
        size = path.stat().st_size
        with path.open("rb") as stream:
            ident = stream.read(16)
            if not ident:
                raise RuntimeError(f"Calibration executable is empty: {path}")
            if ident.startswith(b"#!"):
                stream.seek(0)
                first_line = stream.readline(4097)
                if (len(first_line) > 4096
                        or (size > len(first_line) and b"\n" not in first_line)
                        or not first_line[2:].strip()):
                    raise RuntimeError(f"Invalid executable script header: {path}")
                return
            if len(ident) != 16 or ident[:4] != b"\x7fELF":
                raise RuntimeError(f"Calibration executable is not ELF or a shebang script: {path}")
            elf_class, data_encoding, ident_version = ident[4], ident[5], ident[6]
            if elf_class not in (1, 2) or data_encoding not in (1, 2) or ident_version != 1:
                raise RuntimeError(f"Invalid ELF identification: {path}")
            endian = "<" if data_encoding == 1 else ">"
            header_fmt = endian + ("HHIIIIIHHHHHH" if elf_class == 1 else "HHIQQQIHHHHHH")
            header_size = 16 + struct.calcsize(header_fmt)
            stream.seek(0)
            header = stream.read(header_size)
            if len(header) != header_size:
                raise RuntimeError(f"Truncated ELF header: {path}")
            fields = struct.unpack_from(header_fmt, header, 16)
            if elf_class == 1:
                (elf_type, _machine, version, _entry, phoff, shoff, _flags,
                 ehsize, phentsize, phnum, shentsize, shnum, shstrndx) = fields
                expected_phentsize, expected_shentsize = 32, 40
            else:
                (elf_type, _machine, version, _entry, phoff, shoff, _flags,
                 ehsize, phentsize, phnum, shentsize, shnum, shstrndx) = fields
                expected_phentsize, expected_shentsize = 56, 64
            if elf_type not in (2, 3) or version != 1 or ehsize != header_size:
                raise RuntimeError(f"Invalid ELF header fields: {path}")
            if phnum == 0 or phnum == 0xffff or shnum == 0 or shstrndx == 0xffff:
                raise RuntimeError(f"Missing or extended ELF table numbering: {path}")
            if phentsize != expected_phentsize or phoff + phentsize * phnum > size:
                raise RuntimeError(f"Truncated ELF program-header table: {path}")
            if shnum and (shentsize != expected_shentsize or shoff + shentsize * shnum > size):
                raise RuntimeError(f"Truncated ELF section-header table: {path}")
            if shstrndx >= shnum and shstrndx != 0:
                raise RuntimeError(f"Invalid ELF section-name table index: {path}")

            stream.seek(phoff)
            for _ in range(phnum):
                entry = stream.read(phentsize)
                if len(entry) != phentsize:
                    raise RuntimeError(f"Truncated ELF program header: {path}")
                if elf_class == 1:
                    (_ptype, offset, _vaddr, _paddr, filesz, _memsz, _flags, _align) = struct.unpack(endian + "IIIIIIII", entry)
                else:
                    (_ptype, _flags, offset, _vaddr, _paddr, filesz, _memsz, _align) = struct.unpack(endian + "IIQQQQQQ", entry)
                if offset + filesz > size:
                    raise RuntimeError(f"ELF segment exceeds file bounds: {path}")

            stream.seek(shoff)
            for _ in range(shnum):
                entry = stream.read(shentsize)
                if len(entry) != shentsize:
                    raise RuntimeError(f"Truncated ELF section header: {path}")
                if elf_class == 1:
                    (_name, section_type, _flags, _addr, offset, section_size,
                     _link, _info, _align, _entsize) = struct.unpack(endian + "IIIIIIIIII", entry)
                else:
                    (_name, section_type, _flags, _addr, offset, section_size,
                     _link, _info, _align, _entsize) = struct.unpack(endian + "IIQQQQIIQQ", entry)
                if section_type != 8 and offset + section_size > size:  # SHT_NOBITS has no file bytes.
                    raise RuntimeError(f"ELF section exceeds file bounds: {path}")
    except OSError as error:
        raise RuntimeError(f"Cannot validate calibration executable {path}: {error}") from error
    except struct.error as error:
        raise RuntimeError(f"Malformed ELF structure: {path}") from error


def _verify_blob(path: Path, expected_sha: str, expected_mode: int) -> None:
    try:
        info = path.lstat()
    except OSError as error:
        raise RuntimeError(f"Pinned executable is missing: {path}") from error
    if not stat.S_ISREG(info.st_mode):
        raise RuntimeError(f"Pinned executable is not a regular file: {path}")
    if stat.S_IMODE(info.st_mode) != expected_mode or not (expected_mode & 0o111):
        raise RuntimeError(f"Pinned executable mode changed: {path}")
    if info.st_size == 0:
        raise RuntimeError(f"Pinned executable is empty: {path}")
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(_CHUNK), b""):
            digest.update(chunk)
    if digest.hexdigest() != expected_sha:
        raise RuntimeError(f"Pinned executable content changed: {path}")
    _validate_executable_format(path)


def _open_source_fd(path: Path) -> int:
    return os.open(path, os.O_RDONLY)


def _copy_stable(source: Path, temporary: Path) -> tuple[str, int, int]:
    """Copy one unchanged executable snapshot, returning digest and modes."""
    try:
        before = source.stat()
        if not stat.S_ISREG(before.st_mode):
            raise RuntimeError(f"Calibration executable is not a regular file: {source}")
        source_mode = stat.S_IMODE(before.st_mode)
        pinned_mode = source_mode & 0o555
        if not (source_mode & 0o111) or not (source_mode & 0o444):
            raise RuntimeError(f"Calibration executable lacks read/execute permission: {source}")
        fd = _open_source_fd(source)
    except OSError as error:
        raise RuntimeError(f"Cannot pin calibration executable {source}: {error}") from error

    digest = hashlib.sha256()
    copied = 0
    try:
        opened = os.fstat(fd)
        if _signature(opened) != _signature(before):
            raise RuntimeError(f"Calibration executable changed before copy: {source}")
        with os.fdopen(fd, "rb", closefd=False) as source_stream, temporary.open("wb") as target:
            for chunk in iter(lambda: source_stream.read(_CHUNK), b""):
                target.write(chunk)
                digest.update(chunk)
                copied += len(chunk)
            target.flush()
            os.fsync(target.fileno())
            os.fchmod(target.fileno(), pinned_mode)
        after = os.fstat(fd)
        current_path = source.stat()
        if (_signature(after) != _signature(before)
                or _signature(current_path) != _signature(before)
                or copied != before.st_size):
            raise RuntimeError(f"Calibration executable changed during copy: {source}")
    except OSError as error:
        raise RuntimeError(f"Failed to copy calibration executable {source}: {error}") from error
    finally:
        os.close(fd)
    _validate_executable_format(temporary)
    return digest.hexdigest(), source_mode, pinned_mode


def _atomic_json(path: Path, payload: dict[str, Any]) -> None:
    calib_state_io.ensure_runtime_directory(path.parent)
    descriptor, temporary_name = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            json.dump(payload, stream, indent=2, ensure_ascii=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.chmod(temporary, 0o600)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def pin_executable(requested_bin: str | os.PathLike[str]) -> str:
    """Return the immutable executable path for native calibration runlists.

    Manual runlist generation has no native execution context and keeps its
    input unchanged. Native callers bind once per worker identity and reuse a
    verified content-addressed copy even after the global binary is replaced.
    """
    requested = os.fsdecode(os.fspath(requested_bin))
    identity = _identity()
    if identity is None:
        return requested

    source = _absolute_source(requested)
    root, binding = _paths(identity, requested, source)
    with _exclusive_lock(binding.with_suffix(binding.suffix + ".lock")):
        calib_recovery.assert_current()
        existing = _read_binding(binding, identity, requested, source)
        if existing is not None:
            return existing

        try:
            resolved_source = source.resolve(strict=True)
        except OSError as error:
            raise RuntimeError(
                f"First executable binding has no source binary: {source}"
            ) from error
        staging = root / "staging"
        staging.mkdir(parents=True, exist_ok=True)
        descriptor, temporary_name = tempfile.mkstemp(
            prefix=f".{resolved_source.name}.", suffix=".tmp", dir=staging,
        )
        os.close(descriptor)
        temporary = Path(temporary_name)
        try:
            sha, source_mode, pinned_mode = _copy_stable(resolved_source, temporary)
            try:
                if source.resolve(strict=True) != resolved_source:
                    raise RuntimeError(
                        f"Calibration executable path changed during copy: {source}"
                    )
            except OSError as error:
                raise RuntimeError(
                    f"Calibration executable disappeared during copy: {source}"
                ) from error
            calib_recovery.assert_current()

            blob = root / "cache" / sha[:2] / sha / f"{pinned_mode:04o}" / source.name
            calib_state_io.ensure_runtime_directory(blob.parent)
            with _exclusive_lock(blob.with_name(blob.name + ".lock")):
                if blob.exists():
                    _verify_blob(blob, sha, pinned_mode)
                else:
                    os.replace(temporary, blob)
                    _verify_blob(blob, sha, pinned_mode)

            record = {
                "schema": _SCHEMA,
                "identity": identity,
                "requested_bin": requested,
                "original_path": str(source),
                "resolved_source_path": str(resolved_source),
                "sha256": sha,
                "source_mode": source_mode,
                "pinned_mode": pinned_mode,
                "pinned_path": str(blob),
            }
            calib_recovery.assert_current()
            _atomic_json(binding, record)
            calib_recovery.assert_current()
            return str(blob)
        finally:
            temporary.unlink(missing_ok=True)
