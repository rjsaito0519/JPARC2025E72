"""Run myrun and verify decode success (stat DONE + fresh ROOT outputs).

myrun can exit 0 even when runs FAILED. Iterators must not treat process exit
alone as success. Mirrors the idea of iterate_tpc_calib's stat / mtime checks,
without polling (callers wait for myrun to finish, then verify).

Default is bsub (no --local). Pass local=True for work-server --local mode.
"""
import hashlib
import json
import os
import fcntl
import stat
import re
import shlex
import subprocess
import tempfile
import time
from contextlib import contextmanager, nullcontext
from pathlib import Path

import yaml

from . import config, input_check, local_key_preflight, runner

MTIME_SLACK_SEC = 2.0
STAT_DIR = config.ANALYZER_DIR / "runmanager" / "stat"


#_____________________________________________________________________________
def decode_cmd(runlist, *, local=False):
    """Shell command: cd analyzer root and run myrun with an absolute runlist."""
    path = Path(runlist).expanduser().resolve()
    local_arg = " --local" if local else ""
    nodes = os.environ.get("E72_LOCAL_NODES", "").strip()
    if local and nodes:
        selected = nodes.split(",")
        if any(not re.fullmatch(r"cw0[1-8]", node) for node in selected):
            runner.fail("E72_LOCAL_NODES must be comma-separated cw01..cw08 names")
        local_arg += " --nodes " + shlex.quote(",".join(dict.fromkeys(selected)))
    return f"cd {shlex.quote(str(config.ANALYZER_DIR))} && ./runmanager/myrun.py {shlex.quote(str(path))}{local_arg}"


#_____________________________________________________________________________
def attempt_runlist(runlist):
    """A unique myrun tag and, for fenced workers, private output ROOT paths."""
    from . import calib_recovery
    ctx = calib_recovery.assert_current()
    label = os.environ.get("E72_DECODE_ATTEMPT_TAG", "").strip()
    if not label and not ctx:
        return Path(runlist)
    label = label or ("exec_"+ctx["execution_id"])
    if not re.fullmatch(r"[A-Za-z0-9_-]{1,48}", label):
        runner.fail("E72_DECODE_ATTEMPT_TAG must contain only letters, digits, _ or -")
    folder = Path(config.WORK_DIR) / "decode_attempt_runlists"
    folder.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(prefix=f"{Path(runlist).stem}_{label}_", suffix=".yml", dir=folder)
    with os.fdopen(fd, "wb") as stream:
        raw = Path(runlist).read_bytes()
        if ctx:
            doc = yaml.safe_load(raw)
            private = Path(config.SCRATCH_DIR)/"decode_attempts"/Path(name).stem
            private.mkdir(parents=True, exist_ok=True)
            from . import decode_inventory
            destination = yaml.safe_load(raw)
            for entry in doc["RUN"].values():
                if isinstance(entry, dict) and "root" in entry:
                    entry["root"] = str(private/Path(str(entry["root"])).name)
            decode_inventory.create_manifest(private, name, runlist, ctx, doc, destination)
            raw = yaml.safe_dump(doc, sort_keys=False).encode()
        stream.write(raw)
    return Path(name)


def publish_attempt_roots(effective, original):
    """Publish only a verified current worker's private outputs."""
    from . import calib_recovery
    if not calib_recovery.assert_current():
        return
    from .param import exclusive_param_lock
    import secrets
    source = yaml.safe_load(Path(effective).read_text())
    destination = yaml.safe_load(Path(original).read_text())
    for key, entry in destination["RUN"].items():
        if not isinstance(entry, dict) or "root" not in entry:
            continue
        target = Path(str(entry["root"])).expanduser()
        if not target.is_absolute():
            target = _workdir(destination)/target
        produced = Path(str(source["RUN"][key]["root"])).resolve()
        if not produced.is_file():
            runner.fail(f"verified decode output missing before publication: {produced}")
        target.parent.mkdir(parents=True, exist_ok=True)
        with exclusive_param_lock(target):
            calib_recovery.assert_current()
            staged = target.with_name(target.name+".publish_"+secrets.token_hex(6))
            try:
                staged.symlink_to(produced)
                os.replace(staged, target)
            finally:
                staged.unlink(missing_ok=True)
    from . import decode_inventory
    decode_inventory.mark_attempt(effective, "published")


#_____________________________________________________________________________
def canonical_roots_preflight(runlist):
    """Stop before decode when a canonical ROOT target is linked or occupied."""
    _keys, roots = expected_runs_and_roots(runlist)
    group_root = Path("/group/had/sks")
    try:
        import grp
        expected_gid = grp.getgrnam("had_sks").gr_gid
    except (KeyError, ImportError):
        expected_gid = None
    for root in roots:
        if root.is_symlink() or root.exists():
            runner.fail(
                f"canonical ROOT target already exists or is a symlink; "
                f"refusing decode before write: {root}"
            )
        parent = root.parent
        if parent.is_symlink() or not parent.is_dir():
            runner.fail(f"canonical ROOT parent is missing or linked: {parent}")
        if not os.access(parent, os.W_OK | os.X_OK):
            runner.fail(f"canonical ROOT parent is not writable by this user: {parent}")
        if expected_gid is not None and root.is_relative_to(group_root):
            current = parent
            while current != group_root and current != current.parent:
                try:
                    info = current.lstat()
                except OSError as error:
                    runner.fail(f"cannot verify canonical ROOT parent {current}: {type(error).__name__}")
                mode = stat.S_IMODE(info.st_mode)
                if (stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode)
                        or info.st_gid != expected_gid or mode & 0o050 != 0o050
                        or not os.access(current, os.R_OK | os.X_OK)):
                    runner.fail(
                        f"canonical ROOT parent lacks had_sks read/traverse access: {current}"
                    )
                current = current.parent
            if current != group_root:
                runner.fail(f"canonical ROOT is outside the expected group path: {root}")


#_____________________________________________________________________________
def _open_canonical_decode_lock(lock_path, group_gid=None):
    """Open a lease lock with durable group-read mode, repairing only our file."""
    lock_path = Path(lock_path)
    flags = os.O_RDWR | os.O_CLOEXEC | getattr(os, "O_NOFOLLOW", 0)
    fd = None
    try:
        try:
            fd = os.open(lock_path, flags | os.O_CREAT | os.O_EXCL, 0o640)
            if group_gid is not None:
                os.fchown(fd, os.getuid(), group_gid)
            os.fchmod(fd, 0o640)
        except FileExistsError:
            info = lock_path.lstat()
            if not stat.S_ISREG(info.st_mode):
                raise PermissionError("canonical decode lease is not a regular file")
            fd = os.open(lock_path, flags)
            info = os.fstat(fd)
            if not stat.S_ISREG(info.st_mode):
                raise PermissionError("canonical decode lease is not a regular file")
            if info.st_uid == os.getuid():
                if group_gid is not None and info.st_gid != group_gid:
                    os.fchown(fd, os.getuid(), group_gid)
                os.fchmod(fd, 0o640)
        return fd
    except BaseException:
        if fd is not None:
            os.close(fd)
        raise


#_____________________________________________________________________________
@contextmanager
def canonical_decode_lease(run, lane):
    """Reject a competing worker before it can write a canonical ROOT file."""
    from . import calib_recovery

    base = calib_recovery.folder(run, lane)
    if base.is_symlink() or not base.is_dir():
        runner.fail(f"canonical decode lease directory is missing or linked: {base}")
    base_real = base.resolve(strict=True)
    lock_path = base_real / "canonical_decode.lock"
    group_root = Path("/group/had/sks").resolve(strict=True)
    group_path = base_real.is_relative_to(group_root)
    gid = None
    if group_path:
        try:
            import grp
            gid = grp.getgrnam("had_sks").gr_gid
        except (KeyError, ImportError):
            runner.fail("cannot verify had_sks group for canonical decode lease")
        current = base_real
        while current != group_root and current != current.parent:
            try:
                info = current.lstat()
            except OSError as error:
                runner.fail(f"cannot verify canonical decode lease parent {current}: {type(error).__name__}")
            mode = stat.S_IMODE(info.st_mode)
            if (stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode)
                    or info.st_gid != gid or mode & 0o050 != 0o050
                    or not os.access(current, os.R_OK | os.X_OK)):
                runner.fail(f"canonical decode lease parent lacks had_sks access: {current}")
            current = current.parent
        info = base_real.stat()
        mode = stat.S_IMODE(info.st_mode)
        if (not os.access(base_real, os.W_OK | os.X_OK)
                or not (mode & stat.S_ISGID or os.getgid() == gid)):
            runner.fail(f"canonical decode lease directory is not safely writable: {base_real}")
    try:
        fd = _open_canonical_decode_lock(lock_path, gid if group_path else None)
        info = os.fstat(fd)
        if (not stat.S_ISREG(info.st_mode)
                or (group_path
                    and (info.st_uid != os.getuid() or info.st_gid != gid
                         or stat.S_IMODE(info.st_mode) != 0o640))):
            os.close(fd)
            runner.fail(f"canonical decode lease lacks had_sks read access: {lock_path}")
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            os.close(fd)
            runner.fail(
                f"another canonical decode still owns {lock_path}; "
                "stop without starting a competing worker"
            )
        try:
            calib_recovery.assert_current(run, lane)
            yield
        finally:
            fcntl.flock(fd, fcntl.LOCK_UN)
            os.close(fd)
    except OSError as error:
        runner.fail(f"cannot acquire canonical decode lease {lock_path}: {type(error).__name__}")


#_____________________________________________________________________________
def stat_path(yml):
    return STAT_DIR / f"{Path(yml).stem}.json"


#_____________________________________________________________________________
def _workdir(doc):
    return Path(str(doc.get("WORKDIR", config.ANALYZER_DIR))).expanduser()


#_____________________________________________________________________________
def expected_runs_and_roots(yml):
    """Return (run_keys, absolute root paths) from the runlist RUN map."""
    path = Path(yml).expanduser().resolve()
    doc = yaml.safe_load(path.read_text())
    if not isinstance(doc, dict) or not isinstance(doc.get("RUN"), dict):
        runner.fail(f"runlist has no RUN map: {path}")
    wd = _workdir(doc)
    keys = []
    roots = []
    for key, entry in doc["RUN"].items():
        if not isinstance(entry, dict) or "root" not in entry:
            continue
        root = Path(str(entry["root"])).expanduser()
        if not root.is_absolute():
            root = wd / root
        keys.append(str(key))
        roots.append(root.absolute())
    if not keys:
        runner.fail(f"runlist has no RUN entries with root: {path}")
    return keys, roots


#_____________________________________________________________________________
def read_stat(path):
    if not path.is_file():
        return None
    raw = path.read_text(encoding="utf-8").strip()
    if not raw:
        return None
    try:
        info = json.loads(raw)
    except json.JSONDecodeError:
        return None
    return info if isinstance(info, dict) else None


#_____________________________________________________________________________
def analyze_stat(info, expected_keys):
    """Return (failed, unfinished, done_count)."""
    failed = []
    unfinished = []
    done_count = 0
    for key in expected_keys:
        item = info.get(key) if info else None
        if not isinstance(item, dict):
            unfinished.append(f"{key}:missing")
            continue
        st = str(item.get("stat", ""))
        if "FAIL" in st.upper():
            failed.append(f"{key}:{st}")
        elif st == "DONE":
            done_count += 1
        else:
            unfinished.append(f"{key}:{st or '?'}")
    return failed, unfinished, done_count


#_____________________________________________________________________________
def check_roots_fresh(roots, t0):
    """Return (missing, stale) absolute path strings."""
    cutoff = t0 - MTIME_SLACK_SEC
    missing = []
    stale = []
    for root in roots:
        if not root.is_file():
            missing.append(str(root))
            continue
        if root.stat().st_mtime < cutoff:
            stale.append(str(root))
    return missing, stale


#_____________________________________________________________________________
def verify_decode(yml, t0, myrun_rc=0):
    """Fail unless this invocation produced fresh DONE stat and ROOT outputs."""
    keys, roots = expected_runs_and_roots(yml)
    sp = stat_path(yml)
    info = read_stat(sp)
    if info is None:
        runner.fail(f"decode stat missing or unreadable: {sp}")
    try:
        stat_mtime = sp.stat().st_mtime
    except OSError as error:
        runner.fail(f"decode stat cannot be checked: {sp} ({type(error).__name__})")
    if stat_mtime < t0 - MTIME_SLACK_SEC:
        runner.fail(f"decode stat is stale from before this invocation: {sp.name}")
    failed, unfinished, done_count = analyze_stat(info, keys)
    if failed or unfinished or done_count != len(keys):
        parts = []
        if failed:
            parts.append("FAILED " + ", ".join(failed))
        if unfinished:
            parts.append("unfinished " + ", ".join(unfinished))
        parts.append(f"done={done_count}/{len(keys)}")
        if myrun_rc != runner.EXIT_OK:
            parts.append(f"myrun_rc={myrun_rc}")
        runner.fail(f"decode not successful ({sp.name}): " + "; ".join(parts))
    missing, stale = check_roots_fresh(roots, t0)
    if missing or stale:
        parts = []
        if missing:
            parts.append("missing " + ", ".join(missing))
        if stale:
            parts.append("stale " + ", ".join(stale))
        runner.fail(f"decode outputs not fresh after myrun: " + "; ".join(parts))
    if myrun_rc != runner.EXIT_OK:
        # Stat and roots look fine but myrun reported failure — still stop.
        runner.fail(f"myrun exited {myrun_rc} despite DONE/fresh roots ({sp.name})")
    runner.info(f"decode OK: {sp.name} done={done_count}/{len(keys)}")


#_____________________________________________________________________________
def calibration_inputs(yml):
    """Hash the runlist, confs and mutable calibration files used by this decode."""
    yml = Path(yml)
    doc = yaml.safe_load(yml.read_text())
    if not isinstance(doc, dict) or not isinstance(doc.get("RUN"), dict):
        runner.fail(f"runlist has no RUN map: {yml}")
    wd = _workdir(doc)
    paths = {yml}
    keys = {"USER", "HDPRM", "HDPHC", "DCGEO", "DCTDC", "DCDRFT", "D5MTX", "TPCPRM"}
    defaults = doc.get("DEFAULT") or {}
    if not isinstance(defaults, dict):
        runner.fail(f"runlist DEFAULT must be a mapping: {yml}")
    for entry in (doc.get("RUN") or {}).values():
        if not isinstance(entry, dict):
            continue
        name = entry.get("conf", defaults.get("conf"))
        if not name:
            continue
        conf = Path(str(name)).expanduser()
        if not conf.is_absolute():
            conf = wd / conf
        paths.add(conf)
        if not conf.is_file():
            continue
        binary = Path(str(entry.get("bin", defaults.get("bin", "")))).name
        if binary == "D5Tracking":
            entry_keys = set(input_check.D5_TRACKING_PARAM_KEYS)
        elif binary == "Hodoscope":
            entry_keys = set(input_check.HODOSCOPE_PARAM_KEYS)
        elif binary in ("BcInTracking", "BcOutTracking"):
            entry_keys = set(input_check.BC_TRACKING_PARAM_KEYS)
        else:
            entry_keys = keys
        for line in conf.read_text().splitlines():
            fields = line.split()
            if len(fields) >= 2 and fields[0].rstrip(":") in entry_keys:
                parameter = Path(fields[1]).expanduser()
                paths.add(parameter if parameter.is_absolute() else wd / parameter)
    snapshot = {}
    for path in paths:
        try:
            snapshot[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
        except FileNotFoundError:
            snapshot[str(path)] = None
    return snapshot


#_____________________________________________________________________________
def _run_number(runlist, *, required=True):
    match = re.search(r"(?:hodo_)?run(\d{5})", Path(runlist).stem)
    if match:
        return int(match.group(1))
    try:
        doc = yaml.safe_load(Path(runlist).read_text())
        for key in (doc.get("RUN") or {}):
            run_match = re.search(r"(\d{5})", str(key))
            if run_match:
                return int(run_match.group(1))
    except (OSError, TypeError, ValueError, yaml.YAMLError):
        pass
    if required:
        runner.fail(f"cannot determine run number for decode log: {runlist}")
    return None


#_____________________________________________________________________________
def _attempt_stat_summary(path):
    info = read_stat(stat_path(path))
    if not isinstance(info, dict) or not info:
        return info, 0
    progress_count = 0
    for row in info.values():
        if not isinstance(row, dict):
            continue
        try:
            progress_count += max(0, int(row.get("prog") or 0))
        except (TypeError, ValueError):
            continue
    return info, progress_count


#_____________________________________________________________________________
def _confirmed_local_prestart_exception(stderr_text):
    """Require a runmanager startup traceback, not merely an empty STAGED stat."""
    text = str(stderr_text or "").lower()
    has_startup_frame = "lnodemanager.py" in text and (
        "in __start_agent" in text or "in start" in text
    )
    exact_startup_error = (
        "runtimeerror: ssh-add failed" in text
        or "runtimeerror: no work server is reachable via ssh" in text
        or "runtimeerror: xdg_runtime_dir is not available" in text
    )
    return has_startup_frame and exact_startup_error


#_____________________________________________________________________________
def _save_decode_failure(attempt_dir, run, lane, kind, reason, check,
                         stdout_path, stderr_path, myrun_rc, effective,
                         segments_started=None, prestart_confirmed=False):
    from . import calib_recovery
    calib_recovery.assert_current()
    stat, progress_count = _attempt_stat_summary(effective)
    failure = local_key_preflight.save_failure(
        attempt_dir, run=run, lane=lane, kind=kind, reason=reason,
        check=check, stdout_path=stdout_path, stderr_path=stderr_path,
        myrun_rc=myrun_rc, runmanager_stat=stat,
        segments_started=segments_started,
        prestart_confirmed=prestart_confirmed,
    )
    failure["segment_progress_observed"] = progress_count
    local_key_preflight.write_json(Path(failure["failure_path"]), failure)
    runner.warn(
        f"local decode failure recorded: {failure['failure_path']} "
        f"(target={failure['host']}, stdout={stdout_path}, stderr={stderr_path})"
    )
    return failure


#_____________________________________________________________________________
def canonical_roots_finalize(runlist, t0):
    """Verify new ROOT ownership and had_sks access after a successful decode."""
    group_root = Path("/group/had/sks")
    try:
        import grp
        expected_gid = grp.getgrnam("had_sks").gr_gid
    except (KeyError, ImportError):
        expected_gid = None
    _keys, roots = expected_runs_and_roots(runlist)
    for root in roots:
        try:
            info = root.lstat()
        except OSError as error:
            runner.fail(f"canonical ROOT cannot be checked after decode: {root} ({type(error).__name__})")
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            runner.fail(f"canonical ROOT output is not a regular file: {root}")
        if info.st_mtime < t0 - MTIME_SLACK_SEC:
            runner.fail(f"canonical ROOT output is not fresh: {root}")
        if expected_gid is not None and root.is_relative_to(group_root):
            if info.st_uid != os.getuid() or info.st_gid != expected_gid:
                runner.fail(f"canonical ROOT has unexpected owner or group: {root}")
            if stat.S_IMODE(info.st_mode) != 0o640:
                try:
                    os.chmod(root, 0o640, follow_symlinks=False)
                    info = root.lstat()
                except OSError as error:
                    runner.fail(f"cannot set had_sks-safe ROOT mode: {root} ({type(error).__name__})")
                if (stat.S_IMODE(info.st_mode) != 0o640
                        or info.st_uid != os.getuid() or info.st_gid != expected_gid):
                    runner.fail(f"canonical ROOT does not have mode 0640 for had_sks: {root}")


#_____________________________________________________________________________
def run_decode(runlist, *, dry_run=False, local=False):
    """Run one fenced decode into canonical ROOT paths and verify its result."""
    if dry_run:
        return _run_decode_once(runlist, dry_run=True, local=local)
    yml = Path(runlist).expanduser().resolve()
    from . import calib_lanes, calib_recovery
    context = calib_recovery.context()
    lane = calib_lanes.active_lane() or "decode"
    run = (int(context["run"]) if context and context.get("run") is not None
           else _run_number(yml, required=False))
    lease = (canonical_decode_lease(run, lane)
             if run is not None and lane in calib_recovery.LANES
             else nullcontext())
    with lease:
        return _run_decode_once(yml, dry_run=False, local=local)


#_____________________________________________________________________________
def _run_decode_once(runlist, *, dry_run=False, local=False):
    """Run myrun once, keep logs, and verify stat DONE + fresh canonical ROOTs."""
    yml = Path(runlist).expanduser().resolve()
    cmd = decode_cmd(yml, local=local)
    from . import calib_output_plan
    if dry_run:
        if yml.is_file():
            try:
                print(calib_output_plan.format_plan(calib_output_plan.plan_decode(yml)))
            except (OSError, TypeError, ValueError) as error:
                runner.fail(f"cannot resolve effective-YAML output plan: {type(error).__name__}: {error}")
        else:
            print(f"[output-plan] unavailable; effective runlist is not generated yet: {yml}")
        print(f"[dry-run] {cmd}")
        return runner.EXIT_OK
    if not yml.is_file():
        runner.fail(f"runlist not found: {yml}")
    try:
        print(calib_output_plan.format_plan(calib_output_plan.plan_decode(yml)))
    except (OSError, TypeError, ValueError) as error:
        runner.fail(f"cannot resolve effective-YAML output plan: {type(error).__name__}: {error}")
    from . import calib_lanes, calib_recovery
    calib_recovery.assert_current()
    active_lane = calib_lanes.active_lane() or "decode"
    context = calib_recovery.context()
    try:
        run = int(context["run"]) if context and context.get("run") is not None else _run_number(yml, required=False)
    except (TypeError, ValueError, OverflowError):
        run = _run_number(yml, required=False)
    calib_recovery.assert_current()
    check = local_key_preflight.probe() if local else {
        "ok": True, "host": os.uname().nodename.split(".")[0],
        "socket": None, "checked_at": None, "identity_count": 0,
        "reason": "local mode is disabled",
    }
    calib_recovery.assert_current()
    attempt_dir = local_key_preflight.new_attempt_directory(run, active_lane, yml.stem)
    calib_recovery.assert_current()
    local_key_preflight.save_preflight(attempt_dir, check)
    if local and not check.get("ok"):
        reason = (
            f"local_key_preflight: no local runmanager key on {check.get('host')}; "
            f"socket={check.get('socket')}; {check.get('reason')}"
        )
        calib_recovery.assert_current()
        failure = local_key_preflight.save_failure(
            attempt_dir, run=run, lane=active_lane, kind="local_key_missing",
            reason=reason, check=check,
        )
        if run is not None:
            calib_recovery.assert_current()
            from . import calib_anomaly
            calib_anomaly.remember_check_reason(
                run, reason + f"; failure={failure['failure_path']}"
            )
        raise SystemExit(runner.EXIT_CHECK)

    before = calibration_inputs(yml)
    effective = yml
    from . import calib_root_retention, canonical_decode_replace
    execution_context = calib_recovery.context()
    execution_id = (execution_context or {}).get("execution_id")
    try:
        lane_lock_held = run is not None and active_lane in calib_recovery.LANES
        if lane_lock_held:
            cleanup = calib_root_retention.sweep_failed_incomplete(
                run, active_lane, lock_held=True,
            )
            if cleanup.get("blocked"):
                runner.warn(f"incomplete ROOT sweep was blocked: {cleanup['blocked']}")
            elif cleanup.get("removed"):
                runner.info(f"removed {len(cleanup['removed'])} receipt-bound failed ROOT(s)")
            replacement = canonical_decode_replace.prepare(
                attempt_dir, effective, run=run, lane=active_lane, execution_id=execution_id,
            )
        else:
            replacement = None
        canonical_roots_preflight(yml)
        calib_root_retention.begin(
            attempt_dir, effective, run=run, lane=active_lane, execution_id=execution_id,
            host=os.uname().nodename.split(".")[0], pid=os.getpid(),
        )
    except BaseException:
        if "replacement" in locals() and replacement is not None:
            try:
                canonical_decode_replace.rollback(replacement, owner_stopped=True, lock_held=True)
                replacement = None
            except (OSError, TypeError, ValueError, PermissionError) as error:
                runner.warn(f"previous canonical ROOT remains in recovery backup: {type(error).__name__}: {error}")
        raise
    runner.info(f"canonical decode runlist: {effective}")
    calib_recovery.assert_current()
    stdout_path = attempt_dir / "myrun.stdout.log"
    stderr_path = attempt_dir / "myrun.stderr.log"
    stdout_path.touch()
    stderr_path.touch()
    launched_cmd = decode_cmd(effective, local=local)
    redirected_cmd = (
        f"{launched_cmd} > {shlex.quote(str(stdout_path))} "
        f"2> {shlex.quote(str(stderr_path))}"
    )
    launch_env = local_key_preflight.noninteractive_myrun_env(check) if local else None
    t0 = time.time()
    try:
        rc, _ = runner.sh(
            redirected_cmd,
            check=False,
            env=launch_env,
            stdin=subprocess.DEVNULL if local else None,
        )
    except (OSError, subprocess.SubprocessError) as error:
        calib_recovery.assert_current()
        stderr_path.write_text(
            f"myrun launcher exception: {type(error).__name__}: {error}\n",
            encoding="utf-8",
        )
        calib_root_retention.update(
            attempt_dir, status="started", myrun_rc=None, stat_path=stat_path(effective),
            detail=f"launcher exception; child state unknown: {type(error).__name__}",
        )
        _save_decode_failure(
            attempt_dir, run, active_lane, "decode_failed_after_start",
            f"myrun launcher exception; child execution state is unknown: {type(error).__name__}: {error}",
            check, stdout_path, stderr_path, None, effective, segments_started=None,
        )
        raise SystemExit(runner.EXIT_FAIL)
    runner.info(f"myrun logs: stdout={stdout_path}; stderr={stderr_path}")
    stat, progress_count = _attempt_stat_summary(effective)
    detail = stderr_path.read_text(errors="replace").strip()
    if len(detail) > 1200:
        detail = detail[-1200:]
    if rc != runner.EXIT_OK:
        calib_root_retention.update(
            attempt_dir, status="failed", myrun_rc=rc, stat_path=stat_path(effective),
            detail="myrun returned nonzero; outputs are not final",
        )
        if replacement is not None:
            try:
                canonical_decode_replace.rollback(replacement, owner_stopped=True, lock_held=True)
                replacement = None
            except (OSError, TypeError, ValueError, PermissionError) as error:
                runner.warn(f"previous canonical ROOT remains in recovery backup: {type(error).__name__}: {error}")
        calib_recovery.assert_current()
        confirmed_prestart = local and _confirmed_local_prestart_exception(detail)
        if confirmed_prestart and progress_count == 0:
            kind = "local_dispatch_unstarted"
            reason = detail or f"myrun failed before local task dispatch (rc={rc})"
            failure = _save_decode_failure(
                attempt_dir, run, active_lane, kind, reason,
                check, stdout_path, stderr_path, rc, effective, segments_started=0,
                prestart_confirmed=True,
            )
            if run is not None:
                calib_recovery.assert_current()
                from . import calib_anomaly
                calib_anomaly.remember_check_reason(
                    run, f"{kind}: {reason}; failure={failure['failure_path']}"
                )
            raise SystemExit(runner.EXIT_CHECK)
        calib_recovery.assert_current()
        _save_decode_failure(
            attempt_dir, run, active_lane, "decode_failed_after_start",
            detail or f"myrun exited {rc}; child execution state is not proven by STAGED/prog=0",
            check, stdout_path, stderr_path, rc, effective,
            segments_started=None,
        )
    try:
        verify_decode(effective, t0, myrun_rc=rc)
        canonical_roots_finalize(effective, t0)
    except SystemExit:
        calib_root_retention.update(
            attempt_dir, status="failed", myrun_rc=rc, stat_path=stat_path(effective),
            detail="stat or fresh canonical ROOT verification failed",
        )
        if replacement is not None:
            try:
                canonical_decode_replace.rollback(replacement, owner_stopped=True, lock_held=True)
                replacement = None
            except (OSError, TypeError, ValueError, PermissionError) as error:
                runner.warn(f"previous canonical ROOT remains in recovery backup: {type(error).__name__}: {error}")
        if rc == runner.EXIT_OK:
            _save_decode_failure(
                attempt_dir, run, active_lane, "decode_verification_failed",
                "myrun returned success but runmanager stat or fresh ROOT verification failed",
                check, stdout_path, stderr_path, rc, effective,
                segments_started=None,
            )
        raise
    after = calibration_inputs(yml)
    changed = sorted(path for path in before.keys() | after.keys()
                     if before.get(path) != after.get(path))
    if changed:
        reason = "calibration inputs changed during decode: " + ", ".join(changed)
        calib_root_retention.update(
            attempt_dir, status="failed", myrun_rc=rc, stat_path=stat_path(effective),
            detail=reason,
        )
        if replacement is not None:
            try:
                canonical_decode_replace.rollback(replacement, owner_stopped=True, lock_held=True)
                replacement = None
            except (OSError, TypeError, ValueError, PermissionError) as error:
                runner.warn(f"previous canonical ROOT remains in recovery backup: {type(error).__name__}: {error}")
        runner.fail(reason + "; stop without fitting this ROOT or retrying decode")
    calib_root_retention.update(
        attempt_dir, status="verified", myrun_rc=rc, stat_path=stat_path(effective),
        detail="runmanager DONE and fresh canonical ROOTs verified",
    )
    if replacement is not None:
        try:
            canonical_decode_replace.commit(
                replacement, verified_new_roots=True, lock_held=True,
            )
        except (OSError, TypeError, ValueError, PermissionError) as error:
            runner.warn(
                f"new canonical ROOT verified; prior backup retained for recovery: "
                f"{type(error).__name__}: {error}"
            )
    return runner.EXIT_OK
