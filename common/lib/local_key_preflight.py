"""Non-interactive checks and failure records for local runmanager launches."""
from __future__ import annotations

from datetime import datetime, timezone
import math
import os
from pathlib import Path
import secrets
import shutil
import socket
import subprocess
import time

from . import calib_recovery, calib_state_io, config

PERSIST_AGENT_REL = Path("rmssh-persist") / "agent"
PREFLIGHT_TIMEOUT_S = 4


def persistent_agent_socket() -> Path | None:
    runtime = str(os.environ.get("XDG_RUNTIME_DIR") or "").strip()
    return Path(runtime) / PERSIST_AGENT_REL if runtime else None


def probe() -> dict:
    """Check the same persistent agent socket used by local runmanager.

    This function never starts an agent or asks for a passphrase.
    """
    host = socket.gethostname().split(".")[0]
    sock = persistent_agent_socket()
    checked_at = datetime.now(timezone.utc).isoformat(timespec="seconds")
    result = {
        "ok": False,
        "host": host,
        "socket": str(sock) if sock else None,
        "checked_at": checked_at,
        "identity_count": 0,
        "reason": "XDG_RUNTIME_DIR is not set" if sock is None else "",
    }
    if sock is None:
        return result
    if not sock.exists():
        result["reason"] = "persistent rmssh agent socket is missing"
        return result
    env = dict(os.environ)
    env["SSH_AUTH_SOCK"] = str(sock)
    try:
        completed = subprocess.run(
            ["ssh-add", "-l"],
            env=env,
            stdin=subprocess.DEVNULL,
            capture_output=True,
            text=True,
            timeout=PREFLIGHT_TIMEOUT_S,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        result["reason"] = f"ssh-add -l could not verify the persistent agent ({type(error).__name__})"
        return result
    identities = [line for line in (completed.stdout or "").splitlines() if line.strip()]
    if completed.returncode == 0 and identities:
        result.update(ok=True, identity_count=len(identities), reason="key loaded")
    else:
        detail = (completed.stderr or completed.stdout or "").strip()
        result["reason"] = "no key loaded in the persistent rmssh agent"
        if detail and "no identities" not in detail.lower():
            result["reason"] += f" ({detail[:240]})"
    return result


def noninteractive_myrun_env(check: dict | None = None) -> dict:
    """Prevent rmssh-start/ssh-add from waiting for a TTY after preflight."""
    env = dict(os.environ)
    sock = (check or {}).get("socket") or persistent_agent_socket()
    if sock:
        env["SSH_AUTH_SOCK"] = str(sock)
    askpass = shutil.which("false")
    if not askpass:
        raise RuntimeError("cannot find false for non-interactive SSH_ASKPASS")
    env["SSH_ASKPASS"] = askpass
    env["SSH_ASKPASS_REQUIRE"] = "force"
    env.setdefault("DISPLAY", ":local-key-preflight")
    return env


def execution_directory(run: int | None, lane: str, source_name: str = "decode") -> Path:
    ctx = calib_recovery.context()
    try:
        context_run = int(ctx.get("run", -1)) if ctx else -1
    except (TypeError, ValueError, OverflowError):
        context_run = -1
    if ctx and run is not None and context_run == int(run) and ctx.get("lane") == lane:
        return calib_recovery.folder(run, lane) / "executions" / str(ctx["execution_id"])
    if run is not None:
        return Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}"
    safe_name = "".join(char if char.isalnum() or char in "-_" else "_" for char in source_name)[:80]
    return Path(config.OUTPUT_DIR) / "calib" / "unidentified_decode" / (safe_name or "decode")


def new_attempt_directory(run: int | None, lane: str, source_name: str = "decode") -> Path:
    base = execution_directory(run, lane, source_name)
    ctx = calib_recovery.context()
    try:
        context_run = int(ctx.get("run", -1)) if ctx else -1
    except (TypeError, ValueError, OverflowError):
        context_run = -1
    if ctx and run is not None and context_run == int(run) and ctx.get("lane") == lane:
        base = base / "decode_attempts"
    else:
        base = base / "decode_attempts" / lane
    calib_state_io.ensure_runtime_directory(base)
    attempt = base / f"{time.strftime('%Y%m%dT%H%M%S', time.gmtime())}_{secrets.token_hex(5)}"
    calib_state_io.ensure_runtime_directory(attempt, exist_ok=False)
    return attempt


def write_json(path: Path, payload: dict) -> None:
    calib_recovery.assert_current()
    calib_state_io.write_json(path, payload)


def save_preflight(attempt_dir: Path, result: dict) -> Path:
    path = Path(attempt_dir) / "preflight.json"
    write_json(path, result)
    return path


def retry_instruction(host: str) -> str:
    return (
        f"実行ノード {host} で ~/local/bin/rmssh-start を実行し、"
        "rmssh-status で鍵が読み込まれたことを確認してから、Webの保存済み設定を確認して再試行してください。"
    )


def save_failure(
    attempt_dir: Path,
    *,
    run: int | None,
    lane: str,
    kind: str,
    reason: str,
    check: dict,
    stdout_path: Path | None = None,
    stderr_path: Path | None = None,
    myrun_rc: int | None = None,
    runmanager_stat: dict | None = None,
    segments_started: int | None = None,
    prestart_confirmed: bool = False,
) -> dict:
    ctx = calib_recovery.context()
    if kind == "local_key_missing":
        retry = retry_instruction(str(check.get("host") or "unknown"))
    else:
        retry = (
            "自動再実行はしていません。保存済み設定を維持したまま、stdout/stderrとsegment状態を確認し、"
            "子処理が残っていないことを確かめてから通常のresume経路を使ってください。"
        )
    data = {
        "schema": 1,
        "run": int(run) if run is not None else None,
        "lane": str(lane),
        "execution_id": str(ctx.get("execution_id")) if ctx else None,
        "host": str(check.get("host") or socket.gethostname().split(".")[0]),
        "socket": check.get("socket"),
        "checked_at": check.get("checked_at"),
        "kind": str(kind),
        "reason": str(reason),
        "retry": retry,
        "attempt_dir": str(attempt_dir),
        "stdout_path": str(stdout_path) if stdout_path else None,
        "stderr_path": str(stderr_path) if stderr_path else None,
        "myrun_rc": myrun_rc,
        "runmanager_stat": runmanager_stat,
        "segments_started": segments_started,
        "prestart_confirmed": bool(prestart_confirmed or kind == "local_key_missing"),
        "recorded_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "recorded_at_epoch": time.time(),
    }
    path = Path(attempt_dir) / "failure.json"
    write_json(path, data)
    data["failure_path"] = str(path)
    return data


def failure_for_state(
    run: int, state: dict, lane: str = "hodo", *, since_epoch: float | None = None
) -> dict | None:
    """Read a failure from the current fenced execution and Web attempt only."""
    if not isinstance(state, dict):
        return None
    execution = state.get("worker_execution")
    if not isinstance(execution, dict):
        return None
    try:
        state_run = int(execution.get("run", -1))
        wanted_run = int(run)
    except (TypeError, ValueError, OverflowError):
        return None
    if state_run != wanted_run or execution.get("lane") != lane:
        return None
    execution_id = str(execution.get("execution_id") or "")
    if not execution_id:
        return None
    base = calib_recovery.folder(wanted_run, lane) / "executions" / execution_id / "decode_attempts"
    try:
        paths = list(base.glob("*/failure.json"))
    except OSError:
        return None
    candidates = []
    for path in paths:
        try:
            mtime = path.stat().st_mtime
        except OSError:
            continue
        try:
            import json
            data = json.loads(path.read_text(encoding="utf-8"))
            if not isinstance(data, dict):
                continue
            data_run = int(data.get("run", -1))
            recorded = data.get("recorded_at_epoch")
            if recorded is None:
                recorded_text = data.get("recorded_at")
                if not isinstance(recorded_text, str):
                    continue
                recorded = datetime.fromisoformat(recorded_text.replace("Z", "+00:00")).timestamp()
            recorded = float(recorded)
        except (OSError, ValueError, TypeError, OverflowError):
            continue
        if (data.get("execution_id") != execution_id or data_run != wanted_run
                or data.get("lane") != lane or not math.isfinite(recorded)):
            continue
        if since_epoch is not None:
            try:
                cutoff = float(since_epoch)
            except (TypeError, ValueError, OverflowError):
                return None
            if not math.isfinite(cutoff) or recorded < cutoff:
                continue
        data["failure_path"] = str(path)
        candidates.append((recorded, mtime, str(path), data))
    # Files can have equal/coarse mtimes or be copied after a newer failure.
    # The attempt's recorded event time determines which failure is current.
    return max(candidates, key=lambda item: item[:3])[3] if candidates else None


def web_failure_message(failure: dict) -> str:
    host = str(failure.get("host") or "不明")
    kind = str(failure.get("kind") or "decode_failure")
    reason = str(failure.get("reason") or "原因の詳細は実行ログを確認してください")
    stdout = failure.get("stdout_path")
    stderr = failure.get("stderr_path")
    logs = ""
    if stdout or stderr:
        logs = "ログ: " + " / ".join(str(path) for path in (stdout, stderr) if path)
    if kind == "local_key_missing" and failure.get("prestart_confirmed") is True:
        lead = f"実行ノード {host} でlocal用SSH鍵を確認できず、decode開始前に停止しました。"
    elif kind == "local_dispatch_unstarted" and failure.get("prestart_confirmed") is True:
        lead = f"実行ノード {host} でrunmanagerの起動処理中に失敗し、子処理を始める前に停止したことをログで確認しました。"
    else:
        count = failure.get("segments_started")
        lead = f"実行ノード {host} でdecodeが失敗しました"
        if isinstance(count, int):
            lead += f"（開始segment数={count}）"
        lead += "。"
    parts = [lead, reason]
    if failure.get("retry"):
        parts.append(str(failure["retry"]))
    if logs:
        parts.append(logs)
    return " ".join(parts)
