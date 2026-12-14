"""Cluster-wide single Socket Mode bot, protected by a shared lifetime lock.

cw01–08 share OUTPUT_DIR. Only one fenced bot may publish the heartbeat or
connect to Slack. Legacy heartbeats require an operator-coordinated restart.
"""
from __future__ import annotations

import atexit
import fcntl
import json
import math
import os
import socket
import subprocess
import sys
import tempfile
import threading
import time
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional

from . import config, local_notify_config

TMUX_SESSION = "e72_calib_slack_bot"
HEARTBEAT_TTL_S = 90.0
HEARTBEAT_INTERVAL_S = 30.0
ENSURE_WAIT_S = 12.0
TRANSPORT_STATUSES = {"connected", "disconnected", "unknown", "starting"}
PROJECT_ROOT = Path(__file__).resolve().parents[2]
BOT_SCRIPT = PROJECT_ROOT / "calibration" / "scripts" / "calib_slack_bot.py"

_heartbeat_stop: Optional[threading.Event] = None
_INSTANCE_LOCK_FD: Optional[int] = None
_INSTANCE_OWNER_TOKEN: Optional[str] = None
_INSTANCE_HEARTBEAT_PUBLISHED = False
_INSTANCE_LOCK_GUARD = threading.RLock()
_ownership_lost = threading.Event()


class OwnershipLostError(RuntimeError):
    """Raised when this process no longer owns the cluster bot lease."""


def ownership_lost_event() -> threading.Event:
    return _ownership_lost


def _mark_ownership_lost(reason: str) -> OwnershipLostError:
    _ownership_lost.set()
    if _heartbeat_stop is not None:
        _heartbeat_stop.set()
    return OwnershipLostError(
        f"Slack bot ownership was superseded or lost: {reason}"
    )


def assert_instance_owner() -> None:
    """Fail closed before bot work when the shared heartbeat no longer matches."""
    with _INSTANCE_LOCK_GUARD:
        if _INSTANCE_LOCK_FD is None and not _INSTANCE_OWNER_TOKEN:
            return
        if _ownership_lost.is_set():
            raise OwnershipLostError("Slack bot ownership was already fenced")
        if _INSTANCE_LOCK_FD is None or not _INSTANCE_OWNER_TOKEN:
            raise _mark_ownership_lost("instance lock is unavailable")
        current = read_heartbeat()
        if not current or current.get("owner_token") != _INSTANCE_OWNER_TOKEN:
            raise _mark_ownership_lost("shared heartbeat token does not match")


#_____________________________________________________________________________
def slack_bot_dir() -> Path:
    return Path(config.OUTPUT_DIR) / "calib" / "slack_bot"


#_____________________________________________________________________________
def heartbeat_path() -> Path:
    return slack_bot_dir() / "heartbeat.json"


#_____________________________________________________________________________
def ensure_lock_path() -> Path:
    return slack_bot_dir() / "ensure.lock"


#_____________________________________________________________________________
def instance_lock_path() -> Path:
    return slack_bot_dir() / "instance.lock"


#_____________________________________________________________________________
def bot_log_path() -> Path:
    return slack_bot_dir() / "bot.log"


#_____________________________________________________________________________
def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


#_____________________________________________________________________________
def _parse_utc(stamp: str) -> Optional[datetime]:
    text = (stamp or "").strip()
    if not text:
        return None
    if text.endswith("Z"):
        text = text[:-1] + "+00:00"
    try:
        dt = datetime.fromisoformat(text)
    except ValueError:
        return None
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return dt.astimezone(timezone.utc)


#_____________________________________________________________________________
def _hostname() -> str:
    return socket.gethostname().split(".")[0]


#_____________________________________________________________________________
def read_heartbeat() -> Optional[dict[str, Any]]:
    path = heartbeat_path()
    if not path.is_file():
        return None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    return data if isinstance(data, dict) else None


#_____________________________________________________________________________
def write_heartbeat(
    *,
    host: Optional[str] = None,
    pid: Optional[int] = None,
    tmux_session: str = TMUX_SESSION,
    started_at: Optional[str] = None,
    owner_token: Optional[str] = None,
    transport_status: str = "unknown",
    transport_checked_at: Optional[str] = None,
) -> dict[str, Any]:
    global _INSTANCE_HEARTBEAT_PUBLISHED
    if _INSTANCE_LOCK_FD is None or not _INSTANCE_OWNER_TOKEN:
        raise RuntimeError("Slack bot heartbeat requires the instance lock")
    slack_bot_dir().mkdir(parents=True, exist_ok=True)
    now = _utc_now()
    with _INSTANCE_LOCK_GUARD:
        active_token = owner_token or _INSTANCE_OWNER_TOKEN
        if _INSTANCE_OWNER_TOKEN and active_token != _INSTANCE_OWNER_TOKEN:
            raise _mark_ownership_lost("heartbeat token argument does not match")
        if active_token and _INSTANCE_OWNER_TOKEN != active_token:
            raise _mark_ownership_lost("instance lock token does not match")
        prev = read_heartbeat() or {}
        if _INSTANCE_OWNER_TOKEN and _INSTANCE_HEARTBEAT_PUBLISHED:
            if prev.get("owner_token") != _INSTANCE_OWNER_TOKEN:
                raise _mark_ownership_lost("shared heartbeat token does not match")
        continuing_owner = bool(
            _INSTANCE_OWNER_TOKEN
            and prev.get("owner_token") == _INSTANCE_OWNER_TOKEN
        )
        status = str(transport_status or "unknown")
        if status not in TRANSPORT_STATUSES:
            status = "unknown"
        payload = {
            "host": host or _hostname(),
            "pid": int(pid if pid is not None else os.getpid()),
            "tmux_session": str(tmux_session or TMUX_SESSION),
            "started_at": (
                started_at
                or (prev.get("started_at") if continuing_owner else None)
                or now
            ),
            "updated_at": now,
            "transport_status": status,
            "transport_checked_at": transport_checked_at or now,
        }
        if active_token:
            payload["owner_token"] = active_token
        path = heartbeat_path()
        fd, temporary_name = tempfile.mkstemp(
            prefix=f".{path.name}.{os.getpid()}.",
            suffix=f".{uuid.uuid4().hex}.tmp",
            dir=path.parent,
        )
        temporary = Path(temporary_name)
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as stream:
                stream.write(json.dumps(payload, indent=2, sort_keys=True) + "\n")
                stream.flush()
                os.fsync(stream.fileno())
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)
        if _INSTANCE_OWNER_TOKEN:
            _INSTANCE_HEARTBEAT_PUBLISHED = True
        return payload


#_____________________________________________________________________________
def clear_heartbeat_if_owner(*, owner_token: Optional[str] = None) -> None:
    data = read_heartbeat()
    if not data:
        return
    expected_token = owner_token or _INSTANCE_OWNER_TOKEN
    if expected_token and data.get("owner_token") != expected_token:
        return
    if str(data.get("host") or "") != _hostname():
        return
    try:
        if int(data.get("pid") or -1) != os.getpid():
            return
    except (TypeError, ValueError):
        return
    path = heartbeat_path()
    try:
        path.unlink(missing_ok=True)
    except OSError:
        pass


#_____________________________________________________________________________
def acquire_instance_lock(
    owner_token: Optional[str] = None,
) -> tuple[bool, str]:
    """Claim the cluster-wide bot lease before publishing a heartbeat or connecting."""
    global _INSTANCE_LOCK_FD, _INSTANCE_OWNER_TOKEN
    global _INSTANCE_HEARTBEAT_PUBLISHED, _ownership_lost
    with _INSTANCE_LOCK_GUARD:
        if _INSTANCE_LOCK_FD is not None:
            if owner_token and owner_token != _INSTANCE_OWNER_TOKEN:
                return False, "this process already owns a different Slack bot lease"
            return True, f"instance lock held; owner={_INSTANCE_OWNER_TOKEN}"
        path = instance_lock_path()
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            lock_fd = os.open(path, os.O_CREAT | os.O_RDWR, 0o600)
        except OSError as exc:
            return False, f"cannot open Slack bot instance lock: {type(exc).__name__}"
        try:
            fcntl.flock(lock_fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            os.close(lock_fd)
            return False, "another Slack bot instance holds the cluster lock"
        except OSError as exc:
            os.close(lock_fd)
            return False, f"cannot acquire Slack bot instance lock: {type(exc).__name__}"
        token = owner_token or uuid.uuid4().hex
        if not token or len(token) > 128:
            fcntl.flock(lock_fd, fcntl.LOCK_UN)
            os.close(lock_fd)
            return False, "invalid Slack bot owner token"
        _INSTANCE_LOCK_FD = lock_fd
        _INSTANCE_OWNER_TOKEN = token
        _INSTANCE_HEARTBEAT_PUBLISHED = False
        _ownership_lost = threading.Event()
        atexit.register(release_instance_lock)
        return True, f"Slack bot instance lock acquired; owner={token}"


#_____________________________________________________________________________
def _instance_lock_available() -> tuple[bool, str]:
    """Probe the persistent lock inode without deleting or replacing it."""
    path = instance_lock_path()
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        lock_fd = os.open(path, os.O_CREAT | os.O_RDWR, 0o600)
    except OSError as exc:
        return False, f"cannot inspect Slack bot instance lock: {type(exc).__name__}"
    try:
        try:
            fcntl.flock(lock_fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return False, "another Slack bot instance holds the cluster lock"
        except OSError as exc:
            return False, f"cannot inspect Slack bot instance lock: {type(exc).__name__}"
        fcntl.flock(lock_fd, fcntl.LOCK_UN)
        return True, "instance lock is free"
    finally:
        os.close(lock_fd)


#_____________________________________________________________________________
def release_instance_lock() -> None:
    """Remove only this owner's heartbeat, then release the persistent lock."""
    global _INSTANCE_LOCK_FD, _INSTANCE_OWNER_TOKEN
    global _INSTANCE_HEARTBEAT_PUBLISHED
    with _INSTANCE_LOCK_GUARD:
        lock_fd = _INSTANCE_LOCK_FD
        owner_token = _INSTANCE_OWNER_TOKEN
        if lock_fd is None:
            return
        clear_heartbeat_if_owner(owner_token=owner_token)
        try:
            fcntl.flock(lock_fd, fcntl.LOCK_UN)
        finally:
            os.close(lock_fd)
            _INSTANCE_LOCK_FD = None
            _INSTANCE_OWNER_TOKEN = None
            _INSTANCE_HEARTBEAT_PUBLISHED = False


#_____________________________________________________________________________
def _pid_alive(pid: int) -> bool:
    if pid <= 0:
        return False
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError:
        return False
    return True


#_____________________________________________________________________________
def _tmux_available() -> bool:
    try:
        result = subprocess.run(
            ["tmux", "-V"],
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return False
    return result.returncode == 0


#_____________________________________________________________________________
def _tmux_has_session(session: str = TMUX_SESSION) -> bool:
    try:
        result = subprocess.run(
            ["tmux", "has-session", "-t", session],
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return False
    return result.returncode == 0


#_____________________________________________________________________________
def heartbeat_is_fresh(
    data: Optional[dict[str, Any]],
    *,
    now: Optional[datetime] = None,
    ttl_s: float = HEARTBEAT_TTL_S,
) -> bool:
    """True if shared heartbeat looks like a live cluster bot."""
    if not isinstance(data, dict):
        return False
    updated = _parse_utc(str(data.get("updated_at") or ""))
    if updated is None:
        return False
    now = now or datetime.now(timezone.utc)
    age = (now - updated).total_seconds()
    if age < 0:
        age = 0.0
    if age > float(ttl_s):
        return False
    host = str(data.get("host") or "")
    try:
        pid = int(data.get("pid") or -1)
    except (TypeError, ValueError):
        return False
    if host == _hostname():
        if not _pid_alive(pid):
            return False
    return True


#_____________________________________________________________________________
def _with_ensure_lock(fn):
    slack_bot_dir().mkdir(parents=True, exist_ok=True)
    with ensure_lock_path().open("a+", encoding="utf-8") as lock_file:
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
        try:
            return fn()
        finally:
            fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)


#_____________________________________________________________________________
def _spawn_bot_tmux(owner_token: str) -> tuple[bool, str]:
    log_path = bot_log_path()
    log_path.parent.mkdir(parents=True, exist_ok=True)
    if _tmux_has_session(TMUX_SESSION):
        return False, (
            f"tmux session {TMUX_SESSION} already exists; "
            "refusing to replace an unverified bot process"
        )
    # Login-less pane: pass the fencing token to the process that claims the lock.
    inner = (
        f"cd {PROJECT_ROOT} && "
        f"env -u E72_CALIB_EXECUTION -u E72_CALIB_LANE "
        f"E72_SLACK_BOT_OWNER_TOKEN={owner_token} "
        f"{sys.executable} {BOT_SCRIPT} >> {log_path} 2>&1"
    )
    try:
        result = subprocess.run(
            ["tmux", "new-session", "-d", "-s", TMUX_SESSION, inner],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        return False, f"tmux spawn failed: {type(exc).__name__}"
    if result.returncode != 0:
        err = (result.stderr or result.stdout or "").strip()
        return False, f"tmux new-session failed: {err or result.returncode}"
    return True, f"tmux session {TMUX_SESSION} started; log={log_path}"


#_____________________________________________________________________________
def _spawn_bot_popen(owner_token: str) -> tuple[bool, str]:
    log_path = bot_log_path()
    log_path.parent.mkdir(parents=True, exist_ok=True)
    try:
        log_file = log_path.open("a", encoding="utf-8")
    except OSError as exc:
        return False, f"cannot open bot log: {type(exc).__name__}"
    try:
        log_file.write(f"\n--- ensure popen {_utc_now()} ---\n")
        log_file.flush()
        try:
            proc = subprocess.Popen(
                [sys.executable, str(BOT_SCRIPT)],
                env={
                    **{key: value for key, value in os.environ.items()
                       if key not in ("E72_CALIB_EXECUTION", "E72_CALIB_LANE")},
                    "E72_SLACK_BOT_OWNER_TOKEN": owner_token,
                },
                cwd=str(PROJECT_ROOT),
                stdout=log_file,
                stderr=subprocess.STDOUT,
                start_new_session=True,
            )
        except OSError as exc:
            return False, f"popen spawn failed: {type(exc).__name__}"
    finally:
        log_file.close()
    return True, f"bot started pid={proc.pid}; log={log_path}"


#_____________________________________________________________________________
def _transport_is_ready(
    data: Optional[dict[str, Any]], *, now: Optional[datetime] = None,
) -> bool:
    """Require a recent transport observation, separately from process liveness."""
    if not isinstance(data, dict) or data.get("transport_status") != "connected":
        return False
    checked = _parse_utc(str(data.get("transport_checked_at") or ""))
    if checked is None:
        return False
    age = max(0.0, ((now or datetime.now(timezone.utc)) - checked).total_seconds())
    return age <= HEARTBEAT_TTL_S


def _wait_for_local_heartbeat(
    *, owner_token: str, timeout_s: float = ENSURE_WAIT_S,
) -> bool:
    deadline = time.time() + float(timeout_s)
    host = _hostname()
    while time.time() < deadline:
        data = read_heartbeat()
        if (
            heartbeat_is_fresh(data)
            and str((data or {}).get("host") or "") == host
            and str((data or {}).get("owner_token") or "") == owner_token
            and _transport_is_ready(data)
        ):
            return True
        time.sleep(0.4)
    return False


#_____________________________________________________________________________
def bot_config_gap_message(status: str) -> str:
    """Human-readable gap list for slack_local.yml Socket Mode setup."""
    data, yaml_status = local_notify_config.load_yaml_config(
        local_notify_config.SLACK_LOCAL,
    )
    gaps: list[str] = []
    if yaml_status != "ok" or data is None:
        return (
            f"slack bot config not ready ({status or yaml_status}); "
            f"fix calibration/config/slack_local.yml "
            f"(enabled:true, bot_enabled:true, token, app_token, "
            f"allowed_user_ids). See wiki Calibration-Automation "
            f"Socket Mode section."
        )
    if data.get("bot_enabled") is not True:
        gaps.append("bot_enabled: true")
    if not str(data.get("token") or "").strip():
        gaps.append("token (xoxb-…)")
    if not str(data.get("app_token") or "").strip():
        gaps.append("app_token (xapp-…, Socket Mode connections:write)")
    if not local_notify_config._id_list(data.get("allowed_user_ids")):
        gaps.append("allowed_user_ids: [U…]")
    if not str(data.get("channel_id") or "").strip() and not local_notify_config._id_list(
        data.get("allowed_channel_ids"),
    ):
        gaps.append("channel_id or allowed_channel_ids")
    if gaps:
        return (
            f"slack bot config incomplete ({status}): need "
            + ", ".join(gaps)
            + " in calibration/config/slack_local.yml"
        )
    return (
        f"slack bot config not ready ({status}); "
        f"check calibration/config/slack_local.yml"
    )


#_____________________________________________________________________________
def _existing_bot_status(
    data: Optional[dict[str, Any]],
) -> Optional[tuple[bool, str]]:
    """Return the safe result for an existing heartbeat, if one is present."""
    path = heartbeat_path()
    if data is None:
        if path.exists():
            return False, "Slack bot heartbeat exists but is unreadable; refusing a duplicate start"
        return None
    if not data.get("owner_token"):
        return False, (
            "legacy Slack bot heartbeat has no instance token; "
            "stop the legacy bot before starting the fenced version"
        )
    if heartbeat_is_fresh(data):
        transport = data.get("transport_status")
        if transport is None:
            return True, (
                f"slack bot already running on {data.get('host')} "
                f"pid={data.get('pid')}; legacy heartbeat, transport unverified"
            )
        if transport == "connected" and _transport_is_ready(data):
            return True, (
                f"slack bot already running on {data.get('host')} "
                f"pid={data.get('pid')}; Socket Mode connected"
            )
        if transport == "connected":
            transport = "unknown (missing or stale transport check)"
        return False, (
            f"Slack bot heartbeat is fresh but Socket Mode is {transport}; "
            "retaining the owner/lock and refusing a duplicate start"
        )
    return None


#_____________________________________________________________________________
def ensure_slack_bot(*, required: bool = False) -> tuple[bool, str]:
    """Ensure exactly one cluster Slack bot; start on this host if needed.

    Returns (ok, message).
    When required=False, missing bot config → ok=True skip (PDF notify only).
    When required=True, missing config or spawn failure → ok=False.
    """
    _cfg, status = local_notify_config.load_slack_bot_config()
    if status != "ok":
        msg = bot_config_gap_message(status)
        if required:
            return False, msg
        return True, f"slack bot ensure skipped ({status}); {msg}"
    if not BOT_SCRIPT.is_file():
        return False, f"missing bot script: {BOT_SCRIPT}"

    existing = _existing_bot_status(read_heartbeat())
    if existing is not None:
        return existing

    def _locked() -> tuple[bool, str]:
        existing = _existing_bot_status(read_heartbeat())
        if existing is not None:
            return existing
        lock_free, lock_message = _instance_lock_available()
        if not lock_free:
            return False, (
                "Slack bot heartbeat is stale but an instance lock is held; "
                f"refusing a duplicate start ({lock_message})"
            )
        owner_token = uuid.uuid4().hex
        if _tmux_available():
            ok_spawn, msg_spawn = _spawn_bot_tmux(owner_token)
        else:
            ok_spawn, msg_spawn = _spawn_bot_popen(owner_token)
        if not ok_spawn:
            return False, msg_spawn
        if not _wait_for_local_heartbeat(owner_token=owner_token):
            current = read_heartbeat() or {}
            if heartbeat_is_fresh(current):
                return False, (
                    "bot start did not publish its fencing token; "
                    f"current owner={current.get('host')}:{current.get('pid')}"
                )
            return False, (
                f"bot spawn reported ok but owned heartbeat not fresh: {msg_spawn}"
            )
        data3 = read_heartbeat() or {}
        return True, (
            f"slack bot ensured on {data3.get('host')} "
            f"pid={data3.get('pid')}; {msg_spawn}"
        )

    return _with_ensure_lock(_locked)


#_____________________________________________________________________________
def socket_transport_status(handler: Any) -> str:
    """Inspect the builtin SDK connection locally; never send a health probe."""
    try:
        client = handler.client
        connected = client.is_connected()
        if connected is False:
            return "disconnected"
        if connected is not True:
            return "unknown"
        session = client.current_session
        sock = session.sock if session is not None else None
        if sock is None:
            return "disconnected"
        try:
            fd = sock.fileno()
            if type(fd) is not int:
                return "unknown"
            if fd < 0:
                return "disconnected"
            sock.getpeername()  # Local kernel metadata only; discard the address.
        except OSError:
            return "disconnected"
        for name in ("current_session_runner", "current_app_monitor", "message_processor"):
            alive = getattr(client, name).is_alive()
            if alive is False:
                return "disconnected"
            if alive is not True:
                return "unknown"
        # Match the installed SDK's stale-pong threshold. A newly connected
        # session may not have received its first pong yet.
        last_pong = session.last_ping_pong_time
        if last_pong is not None:
            interval = session.ping_interval
            if (type(last_pong) not in (int, float)
                    or type(interval) not in (int, float)
                    or not math.isfinite(last_pong) or not math.isfinite(interval)
                    or interval <= 0):
                return "unknown"
            if max(0.0, time.time() - last_pong) > interval * 4:
                return "disconnected"
        return "connected"
    except Exception:
        return "unknown"


def _observed_transport_status(checker) -> str:
    """Do not turn a truthy unknown result into verified readiness."""
    try:
        result = checker()
    except Exception:
        return "unknown"
    if result is True:
        return "connected"
    if result is False:
        return "disconnected"
    if isinstance(result, str) and result in TRANSPORT_STATUSES:
        return result
    return "unknown"


def update_transport_status(handler: Any) -> dict[str, Any]:
    """Publish passive Socket Mode readiness without probing Slack."""
    return write_heartbeat(
        transport_status=socket_transport_status(handler),
        transport_checked_at=_utc_now(),
    )

#_____________________________________________________________________________
def start_heartbeat_loop(
    *,
    interval_s: float = HEARTBEAT_INTERVAL_S,
    tmux_session: str = TMUX_SESSION,
    readiness_checker=None,
) -> None:
    """Write heartbeat now and keep refreshing until process exit."""
    global _heartbeat_stop
    if _INSTANCE_LOCK_FD is None or not _INSTANCE_OWNER_TOKEN:
        raise RuntimeError("Slack bot must acquire the instance lock before heartbeat")
    write_heartbeat(tmux_session=tmux_session, transport_status="starting")
    if _heartbeat_stop is not None:
        return
    stop = threading.Event()
    _heartbeat_stop = stop

    def _loop() -> None:
        while not stop.wait(float(interval_s)):
            try:
                status = "starting"
                if readiness_checker is not None:
                    status = _observed_transport_status(readiness_checker)
                write_heartbeat(
                    tmux_session=tmux_session,
                    transport_status=status,
                    transport_checked_at=_utc_now(),
                )
            except OwnershipLostError as exc:
                print(f"[Error] {exc}; stopping Slack bot", flush=True)
                _mark_ownership_lost(str(exc))
                return
            except OSError:
                pass

    thread = threading.Thread(
        target=_loop, name="calib-slack-bot-heartbeat", daemon=True,
    )
    thread.start()


#_____________________________________________________________________________
def stop_heartbeat_loop() -> None:
    stop = _heartbeat_stop
    if stop is not None:
        stop.set()
