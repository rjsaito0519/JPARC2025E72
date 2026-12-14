"""Run myrun and verify decode success (stat DONE + fresh ROOT outputs).

myrun can exit 0 even when runs FAILED. Iterators must not treat process exit
alone as success. Mirrors the idea of iterate_tpc_calib's stat / mtime checks,
without polling (callers wait for myrun to finish, then verify).

Default is bsub (no --local). Pass local=True for work-server --local mode.
"""
import hashlib
import json
import os
import re
import shlex
import subprocess
import tempfile
import time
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
        roots.append(root.resolve())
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
    """Fail unless all expected runs are DONE and ROOT outputs are fresh."""
    keys, roots = expected_runs_and_roots(yml)
    sp = stat_path(yml)
    info = read_stat(sp)
    if info is None:
        runner.fail(f"decode stat missing or unreadable: {sp}")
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
def run_decode(runlist, *, dry_run=False, local=False):
    """Run myrun, keep per-attempt logs, and verify stat DONE + fresh ROOTs."""
    yml = Path(runlist).expanduser().resolve()
    cmd = decode_cmd(yml, local=local)
    if dry_run:
        print(f"[dry-run] {cmd}")
        return runner.EXIT_OK
    if not yml.is_file():
        runner.fail(f"runlist not found: {yml}")
    from . import calib_lanes, calib_recovery
    calib_recovery.assert_current()
    active_lane = calib_lanes.active_lane() or "decode"
    context = calib_recovery.context()
    try:
        run = int(context["run"]) if context and context.get("run") is not None else _run_number(yml, required=False)
    except (TypeError, ValueError, OverflowError):
        run = _run_number(yml, required=False)
    for attempt in range(3):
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
        effective = attempt_runlist(yml)
        if effective != yml:
            from . import calib_recovery
            if (not calib_recovery.context()
                    and hashlib.sha256(effective.read_bytes()).hexdigest() != before.get(str(yml))):
                runner.fail("runlist changed while preparing the decode attempt; stop before launching")
            runner.info(f"isolated decode attempt: {effective}")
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
        except SystemExit:
            if rc == runner.EXIT_OK:
                _save_decode_failure(
                    attempt_dir, run, active_lane, "decode_verification_failed",
                    "myrun returned success but runmanager stat or fresh ROOT verification failed",
                    check, stdout_path, stderr_path, rc, effective,
                    segments_started=None,
                )
            raise
        from . import decode_inventory
        decode_inventory.mark_attempt(effective, "verified")
        after = calibration_inputs(yml)
        changed = sorted(path for path in before.keys() | after.keys()
                         if before.get(path) != after.get(path))
        if not changed:
            publish_attempt_roots(effective, yml)
            return runner.EXIT_OK
        reason = "calibration inputs changed during decode: " + ", ".join(changed)
        if attempt == 2:
            runner.fail(reason + "; stop without fitting this ROOT")
        runner.warn(reason + f"; decode again ({attempt + 1}/2)")
