"""One calibration tmux session per host; jobs occupy named windows."""
import argparse
import datetime
import fcntl
import hashlib
import json
import os
import re
import shlex
import socket
import subprocess
import sys
import uuid
from pathlib import Path

SESSION = "e72-calib"


def calibration_name(run=None, list_path=None, init=False):
    if list_path is not None:
        path = Path(list_path).resolve()
        stem = re.sub(r"[^A-Za-z0-9_.-]", "-", path.stem)[:32]
        return "list-" + stem + "-" + hashlib.sha256(str(path).encode()).hexdigest()[:8]
    if run is None or run < 1:
        raise ValueError("run number required")
    return ("init-" if init else "run-") + f"{run:05d}"



def _retire_empty_migration(name, window, directory, call):
    """Retire only an adopted legacy shell whose process/TTY identity still matches."""
    registry_path = directory / "migrated_windows.json"
    if not registry_path.is_file():
        return False
    registry = json.loads(registry_path.read_text())
    old = registry.get("windows", {}).get(name)
    if (not old or old.get("window_id") != window
            or registry.get("boot_id") != Path("/proc/sys/kernel/random/boot_id").read_text().strip()):
        return False
    rows = call("list-panes", "-t", window, "-F",
                "#{pane_id}\t#{pane_pid}\t#{pane_current_command}\t#{session_attached}\t#{pane_tty}").stdout.splitlines()
    if len(rows) != 1:
        return False
    pane, number, command, attached, tty = rows[0].split("\t")
    pid = int(number)
    if (pane != old.get("pane") or pid != old.get("pid")
            or command != "bash" or attached != "0"):
        return False
    process = Path("/proc") / number
    raw = (process / "stat").read_text()
    fields = raw[raw.rfind(")") + 2:].split()
    if fields[19] != str(old.get("start_ticks")) or process.stat().st_uid != os.getuid():
        return False
    sid = fields[3]
    for entry in Path("/proc").iterdir():
        if not entry.name.isdigit() or entry.name == number:
            continue
        try:
            if entry.stat().st_uid != os.getuid():
                continue
            raw = (entry / "stat").read_text()
            fields = raw[raw.rfind(")") + 2:].split()
            if fields[1] == number or fields[3] == sid:
                return False
            for fd in ("0", "1", "2"):
                try:
                    if os.readlink(entry / "fd" / fd) == tty:
                        return False
                except OSError:
                    pass
        except OSError:
            continue
    history = call("capture-pane", "-p", "-t", pane, "-S", "-120").stdout
    history = re.sub(r"https?://\S+|xox[baprs]-[A-Za-z0-9-]+", "[redacted]", history)
    archive = directory / (name + "-migration-finished-" + uuid.uuid4().hex[:8] + ".log")
    descriptor = os.open(archive, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(descriptor, "w") as stream:
        stream.write(history)
    call("kill-window", "-t", window)
    del registry["windows"][name]
    temporary = registry_path.with_suffix(".tmp")
    temporary.write_text(json.dumps(registry, indent=2) + "\n")
    os.replace(temporary, registry_path)
    return True


def start_window(name, command, *, cwd=None, state_dir=None, socket_name=None):
    """Refuse duplicate names; retain logs/status while finished windows disappear."""
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}", name):
        raise ValueError("invalid tmux window name")
    if not command or not all(isinstance(x, str) and x for x in command):
        raise ValueError("nonempty command argv required")
    cwd = Path(cwd or Path.cwd()).resolve(strict=True)
    if state_dir is None:
        from . import config
        state_dir = Path(config.OUTPUT_DIR) / "calib" / "tmux" / socket.gethostname().split(".")[0]
    from . import calib_state_io

    directory = Path(state_dir)
    calib_state_io.ensure_runtime_directory(directory)
    tmux = ["tmux"] + (["-L", socket_name, "-f", "/dev/null"] if socket_name else [])

    def call(*args, check=True):
        result = subprocess.run(tmux + list(args), capture_output=True, text=True, timeout=10)
        if check and result.returncode:
            raise RuntimeError(result.stderr.strip() or "tmux command failed")
        return result

    with (directory / "launch.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError("another calibration launch is in progress; retry shortly") from error
        if call("has-session", "-t", "=" + SESSION, check=False).returncode:
            call("new-session", "-d", "-s", SESSION, "-n", "control", "-c", str(cwd))
        windows = call("list-windows", "-t", "=" + SESSION,
                       "-F", "#{window_id}\t#{window_name}").stdout.splitlines()
        matching = [row.split("\t", 1)[0] for row in windows if row.split("\t", 1)[-1] == name]
        if matching and not _retire_empty_migration(name, matching[0], directory, call):
            raise RuntimeError(f"{SESSION}:{name} already exists; use the current window")
        stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        tag = name + "-" + stamp + "-" + uuid.uuid4().hex[:8]
        log = directory / (tag + ".log")
        status = directory / (tag + ".exit")
        fd = os.open(log, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        os.close(fd)
        quoted = " ".join(shlex.quote(x) for x in command)
        shell = "\n".join((
            "set -o pipefail",
            quoted + " < /dev/null 2>&1 | tee -a " + shlex.quote(str(log)),
            "result=$?",
            "printf '%s\\n' \"$result\" > " + shlex.quote(str(status)),
            'exit "$result"',
        ))
        line = "exec /bin/bash -c " + shlex.quote(shell)
        window = call("new-window", "-d", "-P", "-F", "#{window_id}",
                      "-t", SESSION + ":", "-n", name, "-c", str(cwd), line).stdout.strip()
        setting = call("set-window-option", "-t", window, "remain-on-exit", "off", check=False)
        if setting.returncode:
            current = call("list-windows", "-t", "=" + SESSION,
                           "-F", "#{window_id}", check=False).stdout.splitlines()
            if window in current:
                raise RuntimeError("could not configure automatic window closure")
        receipt = {"session": SESSION, "window": name, "window_id": window,
                   "host": socket.gethostname().split(".")[0], "log": str(log),
                   "exit_file": str(status), "cwd": str(cwd)}
        (directory / (tag + ".json")).write_text(json.dumps(receipt, indent=2) + "\n")
        return receipt


def detach_calibration(args, argv, script, *, python=None, state_dir=None, socket_name=None):
    """Use native noninteractive continue behavior and preserve Slack stage gates."""
    run = getattr(args, "run", None)
    listing = getattr(args, "list", None)
    if getattr(args, "list_entry", None) is not None:
        raise ValueError("--detach is for the parent launcher, not --list-entry")
    if listing is not None:
        if run is not None or getattr(args, "init", False):
            raise ValueError("--list cannot be combined with run or --init")
        invalid = any(getattr(args, x, False) for x in ("pion", "kaon", "hodo", "bcin", "bcout", "d5", "auto"))
        if invalid or getattr(args, "momentum", None) is not None:
            raise ValueError("with --list, set particle/stages/auto/momentum in the YAML")
        if not Path(listing).is_file():
            raise ValueError("caliblist does not exist")
    name = calibration_name(run, listing, getattr(args, "init", False))
    command = [python or sys.executable, str(Path(script).resolve())]
    command.extend(x for x in argv if x != "--detach")
    if getattr(args, "dry_run", False):
        return {"session": SESSION, "window": name, "dry_run": True}
    return start_window(name, command, state_dir=state_dir, socket_name=socket_name)


def main(argv=None):
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--name", required=True)
    parser.add_argument("--cwd", type=Path, default=None)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    try:
        print(json.dumps(start_window(args.name, command, cwd=args.cwd), ensure_ascii=False))
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(1, str(error) + "\n")


if __name__ == "__main__":
    main()
