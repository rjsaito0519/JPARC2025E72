import datetime
import fcntl
import os
import secrets
import stat
import shutil
import sys
import time
from contextlib import contextmanager
from pathlib import Path

from . import config


#_____________________________________________________________________________
@contextmanager
def exclusive_param_lock(path, *, timeout_s=600.0):
    """Exclusive flock for read-modify-write of a shared param file.

    Sidecar ``<path>.lock`` so writers can lock before the target exists.
    BcIn/BcOut lanes update the same DCTDC/DCGEO; without this lock one
    chamber's row changes are lost when both do load→edit→save.
    """
    path = Path(path)
    lock_path = Path(str(path) + ".lock")
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    lock_file = lock_path.open("a+", encoding="utf-8")
    deadline = None
    if timeout_s is not None and float(timeout_s) > 0:
        deadline = time.monotonic() + float(timeout_s)
    try:
        while True:
            try:
                fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                if deadline is not None and time.monotonic() >= deadline:
                    raise TimeoutError(
                        f"param lock timeout ({timeout_s}s): {lock_path}"
                    )
                time.sleep(0.05)
        from . import calib_recovery
        calib_recovery.assert_current()
        yield lock_path
    finally:
        try:
            fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)
        finally:
            lock_file.close()


def backup_file(path):
    """Copy path to BACKUP_DIR/param_history/<date>/<name>.<time> before it is overwritten; the copy, or None.
    (Not BACKUP_DIR/param: that directory is an rsync --delete mirror of param/ and loses anything else.)"""
    path = Path(path)
    if not path.exists():
        return None
    now = datetime.datetime.now()
    dst = config.BACKUP_DIR / "param_history" / f"{now:%Y%m%d}" / f"{path.name}.{now:%H%M%S}.{now.microsecond // 1000:03d}"
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(path, dst)
    print(f"backup: {dst}")
    return dst


def _atomic_parameter_bytes(path, data, *, mode=None):
    """Publish only a fully written file; a quota failure leaves the old target intact."""
    path = Path(path).resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        mode = stat.S_IMODE(path.stat().st_mode)
    staged = path.with_name("." + path.name + ".write_" + secrets.token_hex(8))
    fd = None
    try:
        fd = os.open(staged, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666)
        if mode is not None:
            os.fchmod(fd, mode)
        with os.fdopen(fd, "wb") as stream:
            fd = None
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(staged, path)
    finally:
        if fd is not None:
            os.close(fd)
        if staged.exists():
            staged.unlink()


class ParamFile:
    def __init__(self, path: Path):
        self.path = Path(path)
        self.records = [] # List of (is_comment, parts_list)
        if self.path.exists():
            self._read()

    def _read(self):
        self.records = []
        with open(self.path, 'r') as f:
            for line in f:
                s_list = line.split()
                if not s_list or s_list[0].startswith('#'):
                    # Keep raw line text for comments to preserve layout
                    self.records.append((True, [line.strip()]))
                else:
                    self.records.append((False, s_list))

    def get_data_dict(self, key_len=1):
        """
        Get current data as a dictionary.
        key_len: Number of columns to join as the key (default 1).
        """
        data = {}
        for is_comment, parts in self.records:
            if not is_comment and len(parts) >= key_len:
                key = "-".join(parts[:key_len])
                data[key] = parts[key_len:]
        return data

    def key_issues(self, new_data, key_len=1):
        """Compare new_data keys to this file; return (missing, duplicates).

        missing: keys in new_data with no matching data line
        duplicates: keys in new_data that appear more than once in the file
        Does not change records; ParamFile.update keeps its silent skip behavior.
        """
        counts = {}
        for is_comment, parts in self.records:
            if not is_comment and len(parts) >= key_len:
                key = "-".join(parts[:key_len])
                counts[key] = counts.get(key, 0) + 1
        missing = sorted(k for k in new_data if counts.get(k, 0) == 0)
        duplicates = sorted(k for k in new_data if counts.get(k, 0) > 1)
        return missing, duplicates

    def update(self, new_data, key_len=1, start_col=None):
        """
        Surgically update existing data with new values.
        new_data: {key: [val1, val2, ...]}
        key_len: Number of columns that make up the key.
        start_col: Index where the values in new_data[key] should be placed.
                   Defaults to key_len (immediately after the key).
        """
        if start_col is None:
            start_col = key_len
            
        updated_count = 0
        for i, (is_comment, parts) in enumerate(self.records):
            if not is_comment and len(parts) >= key_len:
                key = "-".join(parts[:key_len])
                if key in new_data:
                    old_parts = list(parts)
                    for j, v in enumerate(new_data[key]):
                        target_idx = start_col + j
                        if target_idx < len(old_parts):
                            old_parts[target_idx] = str(v)
                        else:
                            # If new data has more values than existing columns, extend.
                            old_parts.append(str(v))
                    self.records[i] = (False, old_parts)
                    updated_count += 1
        return updated_count

    def update_existing(self, new_data, key_len=1, start_col=None):
        """Update only when every requested key exists exactly once."""
        missing, duplicates = self.key_issues(new_data, key_len=key_len)
        if missing or duplicates:
            details = []
            if missing:
                details.append(f"missing keys: {missing}")
            if duplicates:
                details.append(f"duplicate keys: {duplicates}")
            raise ValueError("parameter update rejected (" + "; ".join(details) + ")")
        updated_count = self.update(new_data, key_len=key_len, start_col=start_col)
        if updated_count != len(new_data):
            raise ValueError(
                f"parameter update count mismatch: {updated_count} != {len(new_data)}"
            )
        return updated_count

    def serialized_text(self):
        """Same byte layout as write(), without touching the file (for content hashing)."""
        lines = []
        for is_comment, parts in self.records:
            if is_comment:
                lines.append(parts[0] + "\n")
            else:
                lines.append("\t".join(parts) + "\n")
        return "".join(lines)

    def write(self, target_path: Path = None):
        """Write records back to file."""
        if target_path is None:
            target_path = self.path
        backup_file(target_path)
        _atomic_parameter_bytes(target_path, self.serialized_text().encode("utf-8"))

    @staticmethod
    def create_from_template(template_path: Path, target_path: Path):
        template_path, target_path = Path(template_path), Path(target_path)
        if not target_path.exists():
            data = template_path.read_bytes()
            if not data.strip():
                raise ValueError(f"Empty parameter template: {template_path.name}")
            _atomic_parameter_bytes(
                target_path, data, mode=stat.S_IMODE(template_path.stat().st_mode),
            )
        return ParamFile(target_path)
