"""Exercise the real checkout from a different cwd without building or installing."""
import os
from pathlib import Path
import subprocess
import unittest


ROOT = Path(__file__).resolve().parents[1]


class SetupEnvironmentTests(unittest.TestCase):
    def bash(self, *args, pythonpath=None):
        env = os.environ.copy()
        for key in ("BASH_ENV", "PYTHONPATH", "CDPATH"):
            env.pop(key, None)
        if pythonpath is not None:
            env["PYTHONPATH"] = pythonpath
        return subprocess.run(
            ["bash", "--noprofile", "--norc", *args], cwd=ROOT / "tests", env=env,
            capture_output=True, text=True, timeout=15,
        )

    def test_setup_preserves_cwd_and_paths_on_repeated_source(self):
        script = r'''
set -eu
before=$PWD
old_path=$PATH
old_python=${PYTHONPATH-}
source "$1/setup.sh"
source "$1/setup.sh"
[[ $PWD == "$before" ]]
[[ ":$PATH:" == *":$1/bin:"* ]]
[[ $PATH == "$old_path" || $PATH == "$1/bin:$old_path" ]]
[[ $PYTHONPATH == "$1/python:$1${old_python:+:$old_python}" ]]
'''
        for value in (None, "/example/path with spaces"):
            with self.subTest(pythonpath=value):
                result = self.bash("-c", script, "setup-test", str(ROOT), pythonpath=value)
                self.assertEqual(result.returncode, 0, result.stderr)

    def test_setup_requires_sourcing(self):
        result = self.bash(str(ROOT / "setup.sh"))
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn("source setup.sh", result.stderr)

    def test_configure_help_and_invalid_arguments_do_not_build(self):
        for arg, status in (("--help", 0), ("--invalid", 2)):
            with self.subTest(arg=arg):
                result = self.bash(str(ROOT / "configure"), arg)
                self.assertEqual(result.returncode, status, result.stderr)
