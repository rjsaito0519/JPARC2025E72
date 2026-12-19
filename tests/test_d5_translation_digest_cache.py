"""Functional SHA256 cache invalidation and fail-closed race regressions."""
import hashlib
import os
from pathlib import Path
import tempfile
import unittest
from unittest import mock

from common.lib import d5_residual_translation as translation


class DigestCacheTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="d5_digest_cache_")
        self.addCleanup(self.temp.cleanup)
        self.folder = Path(self.temp.name)
        self.path = self.folder / "input.bin"
        self.path.write_bytes(b"before")
        with translation._DIGEST_LOCK:
            translation._DIGEST_CACHE.clear()
        self.addCleanup(self.clear_cache)
        self.real_open = Path.open
        self.read_opens = []

    def clear_cache(self):
        with translation._DIGEST_LOCK:
            translation._DIGEST_CACHE.clear()

    def count_open(self, path, *args, **kwargs):
        mode = args[0] if args else kwargs.get("mode", "r")
        if mode == "rb":
            self.read_opens.append(str(path))
        return self.real_open(path, *args, **kwargs)

    def counted(self):
        def opening(path, *args, **kwargs):
            return self.count_open(path, *args, **kwargs)
        return mock.patch.object(Path, "open", opening)

    def aged_clock(self, *paths):
        # Model already-stable inputs without sleeping or falsifying file
        # ctime. Real recent-write/race cases below retain the real clock.
        instant = max(path.stat().st_ctime_ns for path in paths) + 3_000_000_000
        return mock.patch.object(translation.time, "time_ns", return_value=instant)

    def test_unchanged_file_cache_hit_does_not_reopen_content(self):
        with self.aged_clock(self.path), self.counted():
            first = translation.digest(self.path)
            second = translation.digest(self.path)
        self.assertEqual(first, hashlib.sha256(b"before").hexdigest())
        self.assertEqual(second, first)
        self.assertEqual(len(self.read_opens), 1)

    def test_recent_file_is_double_hashed_without_content_cache(self):
        with self.counted():
            first = translation.digest(self.path)
            second = translation.digest(self.path)
        self.assertEqual(first, second)
        self.assertEqual(first, hashlib.sha256(b"before").hexdigest())
        self.assertEqual(len(self.read_opens), 4)
        self.assertEqual(len(translation._DIGEST_CACHE), 0)

    def test_future_ctime_is_double_hashed_without_content_cache(self):
        clock = self.path.stat().st_ctime_ns - 1_000_000_000
        with mock.patch.object(translation.time, "time_ns", return_value=clock), self.counted():
            self.assertEqual(translation.digest(self.path), hashlib.sha256(b"before").hexdigest())
            self.assertEqual(translation.digest(self.path), hashlib.sha256(b"before").hexdigest())
        self.assertEqual(len(self.read_opens), 4)
        self.assertEqual(len(translation._DIGEST_CACHE), 0)

    def test_in_place_mutation_with_restored_mtime_rehashes_via_ctime(self):
        before = self.path.stat()
        with self.counted():
            old = translation.digest(self.path)
            self.path.write_bytes(b"after!")
            os.utime(self.path, ns=(before.st_atime_ns, before.st_mtime_ns))
            after = self.path.stat()
            new = translation.digest(self.path)
        self.assertEqual(after.st_ino, before.st_ino)
        self.assertEqual(after.st_size, before.st_size)
        self.assertEqual(after.st_mtime_ns, before.st_mtime_ns)
        # ctime can collide for same-tick writes on real filesystems. Correct
        # content must still win; do not sleep merely to hide that window.
        self.assertNotEqual(new, old)
        self.assertEqual(new, hashlib.sha256(b"after!").hexdigest())
        self.assertEqual(len(self.read_opens), 4)
        self.assertEqual(len(translation._DIGEST_CACHE), 0)

    def test_replacement_inode_with_same_size_and_mtime_rehashes(self):
        before = self.path.stat()
        replacement = self.folder / "replacement.bin"
        replacement.write_bytes(b"after!")
        os.utime(replacement, ns=(before.st_atime_ns, before.st_mtime_ns))
        with self.aged_clock(self.path, replacement), self.counted():
            old = translation.digest(self.path)
            replacement.replace(self.path)
            after = self.path.stat()
            new = translation.digest(self.path)
        self.assertNotEqual(before.st_ino, after.st_ino)
        self.assertEqual(before.st_size, after.st_size)
        self.assertEqual(before.st_mtime_ns, after.st_mtime_ns)
        self.assertNotEqual(new, old)
        self.assertEqual(new, hashlib.sha256(b"after!").hexdigest())
        self.assertEqual(len(self.read_opens), 2)

    def test_symlink_retarget_uses_new_resolved_file(self):
        other = self.folder / "other.bin"
        other.write_bytes(b"second")
        link = self.folder / "selected.bin"
        link.symlink_to(self.path)
        with self.aged_clock(self.path, other), self.counted():
            old = translation.digest(link)
            link.unlink()
            link.symlink_to(other)
            new = translation.digest(link)
        self.assertEqual(old, hashlib.sha256(b"before").hexdigest())
        self.assertEqual(new, hashlib.sha256(b"second").hexdigest())
        self.assertEqual(len(self.read_opens), 2)

    def test_mutation_during_hash_raises_and_never_publishes_cache_entry(self):
        path = self.path
        real_open = self.real_open
        class MutatingReader:
            def __enter__(self):
                self.stream = real_open(path, "rb")
                self.mutated = False
                return self
            def read(self, size):
                chunk = self.stream.read(size)
                if chunk and not self.mutated:
                    self.mutated = True
                    fd = os.open(path, os.O_WRONLY)
                    try:
                        os.pwrite(fd, b"X", 0)
                    finally:
                        os.close(fd)
                return chunk
            def __exit__(self, *args):
                self.stream.close()
        def changing_open(candidate, *args, **kwargs):
            if Path(candidate) == path and args and args[0] == "rb":
                return MutatingReader()
            return real_open(candidate, *args, **kwargs)
        with mock.patch.object(Path, "open", changing_open):
            with self.assertRaisesRegex(ValueError, "changed"):
                translation.digest(path)
        self.assertEqual(len(translation._DIGEST_CACHE), 0)
        self.assertEqual(translation.digest(path), hashlib.sha256(b"Xefore").hexdigest())

    def test_cache_is_bounded_to2048_and_recent_hit_is_retained(self):
        self.assertEqual(translation._DIGEST_CACHE_MAX, 2048)
        # Simulated stable metadata generations avoid thousands of scratch
        # files. Each miss still hashes a real file; other tests exercise the
        # actual inode/ctime/resolve probes and race checks.
        original = translation._digest_key(self.path)
        epoch = [0]
        def metadata(path):
            return (*original[:4], epoch[0], epoch[0])
        def key(number):
            return (*original[:4], number, number)
        with mock.patch.object(translation, "_digest_key", side_effect=metadata), self.counted():
            for number in range(2048):
                epoch[0] = number
                translation.digest(self.path)
            self.assertEqual(len(self.read_opens), 2048)
            epoch[0] = 0
            translation.digest(self.path)  # Touch the oldest entry.
            self.assertEqual(len(self.read_opens), 2048)
            epoch[0] = 2048
            translation.digest(self.path)
            self.assertEqual(len(translation._DIGEST_CACHE), 2048)
            self.assertIn(key(0), translation._DIGEST_CACHE)
            self.assertNotIn(key(1), translation._DIGEST_CACHE)
            epoch[0] = 1
            translation.digest(self.path)
            self.assertEqual(len(self.read_opens), 2050)
            self.assertEqual(len(translation._DIGEST_CACHE), 2048)


if __name__ == "__main__":
    unittest.main()
