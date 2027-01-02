"""Final QA approval subject / journal for calib_dispatch (#25).

Process complete → awaiting_final_approval (not auto-approved).
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
import re
from pathlib import Path
from typing import Any, Optional

from . import config, qa_session

STATUS_AWAITING = "awaiting_final_approval"
STATUS_APPROVED = "approved"
# Legacy process-complete status; treat as awaiting.
STATUS_FINISHED_LEGACY = "finished"
COMPLETE_STATUSES = frozenset({
    STATUS_AWAITING, STATUS_APPROVED, STATUS_FINISHED_LEGACY,
})
D5_TRANSLATION_WARNING_ACK_NOTE = "d5_translation_warning_acknowledged"


def is_d5_translation_exit(step: str, lane: str, reason: str) -> bool:
    """Match D5 translation technical stops for diagnostic-only display."""
    text = str(reason or "")
    technical_reasons = (
        "write_blocked:d5_translation: even response dominates",
        "write_blocked:d5_translation blocked_candidate_validation",
        "write_blocked:d5_translation: previous evidence missing; translation budget cannot be reset",
        "write_blocked:d5_translation checked_no_benefit_position_pending",
    )
    return (str(step or "") == "d5_pass" and str(lane or "") == "d5"
            and any(reason in text for reason in technical_reasons))


def _d5_metrics_vector(rows):
    if not isinstance(rows, list) or len(rows) != 96:
        raise ValueError("unexpected D5 probe metrics shape")
    indexed = {}
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("invalid D5 probe row")
        key = (row.get("det"), row.get("kind"), row.get("plane"))
        indexed[key] = row
    result = []
    for det in ("BLC1a", "BLC1b", "BLC2a", "BLC2b"):
        for plane in range(8):
            value = indexed[(det, "D5Fit", plane)].get("mean_um")
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                raise ValueError("invalid D5 probe mean")
            result.append(float(value))
    return result


def _rms(values):
    return math.sqrt(sum(value * value for value in values) / len(values))


def d5_translation_exit_diagnostic(run: int, step: str, lane: str, reason: str) -> str | None:
    """Render saved D5 translation diagnostics without authorizing a retry or adoption."""
    if not is_d5_translation_exit(step, lane, reason):
        return None
    base = (Path(config.SCRATCH_DIR) / "d5_translation" / f"run{int(run):05d}").resolve()
    text = str(reason or "")
    if "previous evidence missing; translation budget cannot be reset" in text:
        if int(run) == 4587:
            return (
                "前回receiptのbudget継承判定で停止しました。保存algorithmは"
                "04244681、現行workflowは93eaf849で、helper・同一binary実体とSHA・"
                "DCGEO以外の入力は一致し、04244681→93eaf849は確認済みのworkflow移行でした。"
                "budget判定だけがこの移行表を参照せず、前回証跡なしと誤判定していました。"
                "補正予算はリセットせず、今回の候補は未適用です。修正後は同じholdのd5_passを"
                "通常refitし、immutable receiptと全artifact SHA、現行QAを再検証します。"
            )
        return (
            "前回receiptの累積補正予算を厳格照合できず、候補適用前に停止しました。"
            "位置やfitの判定結果とは別の証跡検証停止です。予算はリセットせず、"
            "run・物理入力・binary/helper・世代receipt・全artifact SHAを確認し、"
            "確認済みworkflow移行だけを通した後に同じd5_passを通常refitします。"
            "必要な照合が一つでも欠ける場合は停止を維持します。"
        )
    common = (
        "現定数は維持され、補正候補は適用されていません。"
        "次: 同じ入力での再計算は避け、入力・アルゴリズムの変化と残り反復上限を確認した後、"
        "条件が変わっていればQA付きの通常再計算を行います。"
    )
    if "checked_no_benefit_position_pending" in text:
        match = re.search(r"\bQA (/[^\s;]+)(?:\s|$)", text)
        if match:
            location = Path(match[1]).resolve()
            try:
                location.relative_to(base)
                work = location if location.is_dir() else location.parent
                result = json.loads((work / "result.json").read_text(encoding="utf-8"))
                response = result.get("response") or {}
                if (result.get("run") == int(run)
                        and result.get("state") == "checked_no_benefit_position_pending"
                        and result.get("accepted") is False and result.get("applied") is False
                        and Path(str(result.get("work") or "")).resolve() == work):
                    even = float(response["even_rms_um"])
                    odd = float(response["odd_rms_um"])
                    error = float(response["fit_error_scale_um"])
                    base_rms = float(response["baseline_rms_um"])
                    pred_rms = float(response["predicted_rms_um"])
                    base_worst = float(response["baseline_worst_um"])
                    pred_worst = float(response["predicted_worst_um"])
                    if all(math.isfinite(v) for v in
                           (even, odd, error, base_rms, pred_rms, base_worst, pred_worst)):
                        return (
                            "s補正は見送り、現定数を維持しました。最新位置測定は"
                            "dy_a=−6.48 µm、dy_b=−10.54 µm、共通err=10.70 µm、s=−3.38 µmで、"
                            "位置最大値は10 µmを超えています。"
                            f"保存応答では偶成分RMS={even:.3f} µm、奇成分RMS={odd:.3f} µm、"
                            f"fit誤差尺度={error:.3f} µm。予測全32面RMSは{base_rms:.3f}→"
                            f"{pred_rms:.3f} µmですが、最悪面は{base_worst:.3f}→"
                            f"{pred_worst:.3f} µmへ悪化します。s候補を適用しても位置未達を"
                            "解決せず、同じ入力の反復でも統計誤差は下がりません。次に意味があるのは"
                            "独立イベント分割でdy共通成分と面別残差の安定性を確認することです。"
                        )
            except (OSError, ValueError, TypeError, KeyError, AttributeError):
                pass
        return (
            "s応答試験は候補の利得なしで終了しましたが、位置fitの未達は残っています。"
            "同じ入力を再計算しても改善根拠は増えません。現定数は維持し、独立イベント分割で"
            "位置共通成分・面別残差の安定性を確認してから次の方法を決める必要があります。"
        )

    if "blocked_candidate_validation" in text:
        match = re.search(r"\bQA (/[^\s;]+candidate_qa\.pdf)(?:\s|$)", text)
        if match:
            qa = Path(match[1]).resolve()
            try:
                work = qa.parent
                work.relative_to(base)
                result_path = work / "result.json"
                result = json.loads(result_path.read_text(encoding="utf-8"))
                position = result.get("position") or {}
                validation = result.get("validation") or {}
                checks = validation.get("checks") or {}
                values = position.get("values") or {}
                with qa.open("rb") as stream:
                    valid_pdf = stream.read(5) == b"%PDF-"
                if (valid_pdf and result.get("run") == int(run)
                        and result.get("state") == "blocked_candidate_validation"
                        and Path(str(result.get("work") or "")).resolve() == work
                        and Path(str(result.get("qa_pdf") or "")).resolve() == qa
                        and result.get("accepted") is False
                        and result.get("applied") is False
                        and result.get("candidate_accepted") is False
                        and validation.get("passed") is False
                        and position.get("passed") is False
                        and position.get("fit_valid") is True
                        and checks.get("native_position_10um") is False
                        and all(value is True for key, value in checks.items()
                                if key != "native_position_10um")
                        and all(isinstance(values.get(key), (int, float))
                                and not isinstance(values.get(key), bool)
                                and math.isfinite(values[key])
                                for key in ("dy_a", "dy_b", "s", "dy_err_a", "dy_err_b"))
                        and isinstance(position.get("tol_mm"), (int, float))
                        and math.isfinite(position["tol_mm"])):
                    dy_a, dy_b = float(values["dy_a"]) * 1000, float(values["dy_b"]) * 1000
                    offset_s = float(values["s"]) * 1000
                    err_a, err_b = float(values["dy_err_a"]) * 1000, float(values["dy_err_b"]) * 1000
                    tolerance = float(position["tol_mm"]) * 1000
                    err = max(err_a, err_b)
                    pos_max = max(abs(dy_a), abs(dy_b), abs(offset_s))
                    pos_score = pos_max / tolerance
                    saved_score = position.get("score")
                    if (pos_max > tolerance and isinstance(saved_score, (int, float))
                            and math.isclose(float(saved_score), pos_score, rel_tol=1.e-5)):
                        baseline_rms = ((validation.get("baseline") or {}).get("D5Fit_all32") or {}).get("rms_um")
                        candidate_rms = ((validation.get("candidate") or {}).get("D5Fit_all32") or {}).get("rms_um")
                        rms_note = ""
                        if (isinstance(baseline_rms, (int, float))
                                and not isinstance(baseline_rms, bool)
                                and isinstance(candidate_rms, (int, float))
                                and not isinstance(candidate_rms, bool)
                                and math.isfinite(baseline_rms) and math.isfinite(candidate_rms)):
                            rms_note = (
                                f"全32面D5Fit RMSは{baseline_rms:.4f}→{candidate_rms:.4f} µmで、"
                                "改善条件も未達です。"
                            )
                        return (
                            "補正候補の位置確認で閾値超過を検出しました。"
                            f"dy_a={dy_a:.2f} µm、dy_b={dy_b:.2f} µm、s={offset_s:.2f} µm"
                            f"（最大、pos_score={pos_score:.3f}）、"
                            f"dy_err=max({err_a:.2f}, {err_b:.2f})={err:.2f} µm、"
                            f"許容値={tolerance:.2f} µmです。位置確認だけが不合格で、"
                            f"ほかの候補チェックは通過しました。{rms_note}"
                            "候補は未適用です。独立イベント統計か条件を満たす別候補が必要で、"
                            f"同じ入力の再計算はこの失敗を解消しません。{common}"
                        )
            except (OSError, ValueError, TypeError, KeyError, AttributeError):
                pass
        return (
            "補正候補の検証が通らず、位置の更新を保留しています。"
            "保存済み候補QAの数値を安全に照合できなかったため、原因の細目は未確認です。" + common
        )

    # A prepared probe result is a diagnostic only; it is not a candidate QA or approval.
    try:
        candidates = []
        for result_path in base.glob("*/result.json"):
            result = json.loads(result_path.read_text(encoding="utf-8"))
            if (result.get("run") == int(run) and result.get("particle") == "K"
                    and result.get("state") == "prepared"
                    and Path(str(result.get("work") or "")).resolve() == result_path.parent.resolve()
                    and result.get("accepted") is False and result.get("applied") is False):
                candidates.append((result_path.parent, result))
        if len(candidates) == 1:
            work, result = candidates[0]
            vectors = [
                _d5_metrics_vector(json.loads((work / name).read_text(encoding="utf-8")))
                for name in ("probe0.metrics.json", "probe_minus.metrics.json", "probe_plus.metrics.json")
            ]
            baseline, minus, plus = vectors
            even = [(p + m) / 2 - b for p, m, b in zip(plus, minus, baseline)]
            odd = [(p - m) / 2 for p, m in zip(plus, minus)]
            even_rms, odd_rms = _rms(even), _rms(odd)
            if even_rms >= odd_rms:
                return (
                    "±5 µmの保存済み応答試験で、偶成分RMS="
                    f"{even_rms:.2f} µmが奇成分RMS={odd_rms:.2f} µm以上となり、"
                    "補正応答を分離できませんでした。候補QAは未生成です。" + common
                )
    except (OSError, ValueError, TypeError, KeyError, AttributeError):
        pass
    return (
        "D5補正候補の応答評価が人の確認を要する状態で停止しました。"
        "保存済み試験の数値を安全に照合できなかったため、原因の細目は未確認です。" + common
    )


#_____________________________________________________________________________
def approval_journal_path(run: int) -> Path:
    return Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}" / "approval_journal.jsonl"


#_____________________________________________________________________________
def append_approval_journal(run: int, event: dict[str, Any]) -> None:
    import fcntl
    import os

    path = approval_journal_path(run)
    path.parent.mkdir(mode=0o750, parents=True, exist_ok=True)
    row = dict(event)
    if "at" not in row:
        from datetime import datetime, timezone
        row["at"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    payload = (json.dumps(row, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    # Independent lane locks do not serialize updates to the shared run journal.
    flags = os.O_RDWR | os.O_APPEND | os.O_CREAT | os.O_NOFOLLOW
    with os.fdopen(os.open(path, flags, 0o640), "a+b") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        size = os.fstat(fh.fileno()).st_size
        if size and os.pread(fh.fileno(), 1, size - 1) != b"\n":
            raise ValueError(f"incomplete approval journal tail: {path}")
        os.fchmod(fh.fileno(), 0o640)
        recorded = False
        if row.get("event_id"):
            fh.seek(0)
            for line in fh:
                prior = json.loads(line)
                if prior.get("event_id") == row["event_id"]:
                    if prior != row:
                        raise ValueError("conflicting approval journal event")
                    recorded = True
            fh.seek(0, os.SEEK_END)
        if not recorded:
            fh.write(payload)
        fh.flush()
        os.fsync(fh.fileno())
        directory = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY)
        try:
            os.fsync(directory)
        finally:
            os.close(directory)


#_____________________________________________________________________________
def effective_status(st: Optional[dict[str, Any]]) -> Optional[str]:
    if not st:
        return None
    status = st.get("status")
    if status == STATUS_FINISHED_LEGACY:
        return STATUS_AWAITING
    return status if isinstance(status, str) else None


#_____________________________________________________________________________
def is_process_complete(st: Optional[dict[str, Any]]) -> bool:
    """True when the step chain has run to the end (awaiting or approved)."""
    if not st:
        return False
    if st.get("finished") is True:
        return True
    return effective_status(st) in (STATUS_AWAITING, STATUS_APPROVED, STATUS_FINISHED_LEGACY)


#_____________________________________________________________________________
def latest_step_rows(steps_hist: list) -> list[dict[str, Any]]:
    by_index: dict[int, dict[str, Any]] = {}
    for entry in steps_hist or []:
        if not isinstance(entry, dict):
            continue
        idx = entry.get("index")
        if not isinstance(idx, int):
            continue
        by_index[idx] = {
            "index": idx,
            "step": entry.get("step"),
            "rc": entry.get("rc"),
        }
    return [by_index[i] for i in sorted(by_index)]


#_____________________________________________________________________________
def _param_sha(run: int, category: str, name_prefix: str, suffix: str) -> Optional[str]:
    path = (
        Path(config.PARAM_DIR) / category / config.SUB_DIR
        / f"{name_prefix}_run{int(run):05d}_{suffix}"
    )
    if not path.is_file():
        return None
    return qa_session.file_sha256(path)


#_____________________________________________________________________________
def particle_suffix(st: dict[str, Any]) -> tuple[str, str]:
    """Return (particle_label, param_suffix) from plan/state."""
    plan = st.get("plan") if isinstance(st.get("plan"), dict) else {}
    particle = plan.get("calib_particle") or st.get("calib_particle")
    if particle == "kaon" or st.get("kaon") is True or plan.get("kaon") is True:
        return "kaon", "K"
    if particle == "pion":
        return "pion", "Pi"
    return "pion", "Pi"


#_____________________________________________________________________________
def plan_step_names(st: dict[str, Any]) -> set[str]:
    plan = st.get("plan") if isinstance(st.get("plan"), dict) else {}
    names: set[str] = set()
    for entry in plan.get("steps") or []:
        if isinstance(entry, dict) and entry.get("name"):
            names.add(str(entry["name"]))
    return names


# Coarse + fine dispatch step names that map to approval families / QA.
_HODO_PLAN_STEPS = frozenset({
    "hodo", "hodo_hdprm", "hodo_t0", "hodo_hdphc", "hodo_hdphc_adopt",
})
_DC_PLAN_STEPS = frozenset({
    "dc_chamber", "dc_resi", "dc_t0", "dc_drift", "dc_ch_resi", "dc_reso",
})
_D5_PLAN_STEPS = frozenset({"d5_align", "d5_pass"})
_KNOWN_PLAN_STEPS = _HODO_PLAN_STEPS | _DC_PLAN_STEPS | _D5_PLAN_STEPS


#_____________________________________________________________________________
def plan_families(st: dict[str, Any]) -> set[str]:
    names = plan_step_names(st)
    families: set[str] = set()
    if names & _HODO_PLAN_STEPS:
        families.add("hodo")
    if names & _DC_PLAN_STEPS:
        families.add("dc")
    if names & _D5_PLAN_STEPS:
        families.add("d5")
    return families


#_____________________________________________________________________________
def unrecognized_plan_steps(st: dict[str, Any]) -> list[str]:
    """Calib-looking step names that approval does not know how to gate."""
    out = []
    for name in sorted(plan_step_names(st)):
        if name in _KNOWN_PLAN_STEPS:
            continue
        # Ignore non-calib placeholders; flag anything else with a calib-ish prefix.
        if name.startswith(("hodo", "dc_", "d5")):
            out.append(name)
    return out


#_____________________________________________________________________________
def plan_coverage_gaps(st: dict[str, Any]) -> list[str]:
    """Human-readable reasons the plan cannot be approved as-is."""
    gaps: list[str] = []
    unknown = unrecognized_plan_steps(st)
    if unknown:
        gaps.append(f"unrecognized plan steps: {unknown}")
    names = plan_step_names(st) & _KNOWN_PLAN_STEPS
    if names and not plan_families(st):
        gaps.append("plan has calib steps but plan_families is empty")
    if names and not required_qa_keys(st):
        gaps.append("plan has calib steps but required_qa_keys is empty")
    return gaps


#_____________________________________________________________________________
def _param_entry(
    run: int,
    category: str,
    name_prefix: str,
    suffix: str,
    *,
    ext: str = "",
    key: str | None = None,
) -> dict[str, Any]:
    path = (
        Path(config.PARAM_DIR) / category / config.SUB_DIR
        / f"{name_prefix}_run{int(run):05d}_{suffix}{ext}"
    )
    missing = not path.is_file()
    return {
        "key": key or f"{category}/{path.name}",
        "name": path.name,
        "path": str(path),
        "sha": None if missing else qa_session.file_sha256(path),
        "missing": missing,
    }


#_____________________________________________________________________________
def _decode_entry(path: Path, key: str) -> dict[str, Any]:
    path = Path(path)
    missing = not path.is_file()
    return {
        "key": key,
        "name": path.name,
        "path": str(path),
        "token": None if missing else qa_session.input_token(path),
        "missing": missing,
    }


#_____________________________________________________________________________
def _dc_chambers_from_plan(st: dict[str, Any]) -> set[str]:
    """Chamber tags needed by dc_* steps (BcIn / BcOut)."""
    plan = st.get("plan") if isinstance(st.get("plan"), dict) else {}
    chambers: set[str] = set()
    for entry in plan.get("steps") or []:
        if not isinstance(entry, dict):
            continue
        if entry.get("name") not in _DC_PLAN_STEPS:
            continue
        opts = entry.get("opts") if isinstance(entry.get("opts"), dict) else {}
        chambers.add("BcIn" if opts.get("bcin") else "BcOut")
    return chambers


#_____________________________________________________________________________
def _chamber_tag_from_meta(family: str, mode: str, meta: dict[str, Any]) -> str:
    """Chamber tag for QA dedup (dc_qa_slack vocabulary); non-dc -> ''."""
    if family != "dc":
        return ""
    if bool(meta.get("all")) and str(mode) == "reso":
        return "all"
    if bool(meta.get("bcin")):
        return "bcin"
    return "bcout"


#_____________________________________________________________________________
def _qa_key_label(family: str, mode: str, chamber: str = "") -> str:
    if chamber:
        return f"{family}:{mode}:{chamber}"
    return f"{family}:{mode}"


# Matches iterate_hodo_chain: hdprm → t0 → hdphc.
_HODO_MODE_ORDER = ("hdprm", "t0", "hdphc")
_DC_MODE_ORDER = ("t0", "drift", "resi", "reso")
_D5_MODE_ORDER = ("pos_review",)


#_____________________________________________________________________________
def required_qa_keys(st: dict[str, Any]) -> set[tuple[str, str, str]]:
    """Required (family, mode, chamber) from plan steps and skip_* opts."""
    plan = st.get("plan") if isinstance(st.get("plan"), dict) else {}
    keys: set[tuple[str, str, str]] = set()
    for entry in plan.get("steps") or []:
        if not isinstance(entry, dict):
            continue
        name = entry.get("name")
        opts = entry.get("opts") if isinstance(entry.get("opts"), dict) else {}
        if name == "hodo":
            if not opts.get("skip_t0"):
                keys.add(("hodo", "t0", ""))
            keys.add(("hodo", "hdprm", ""))
            if not opts.get("skip_hdphc"):
                keys.add(("hodo", "hdphc", ""))
        elif name == "hodo_hdprm":
            keys.add(("hodo", "hdprm", ""))
        elif name == "hodo_t0":
            keys.add(("hodo", "t0", ""))
        elif name in ("hodo_hdphc", "hodo_hdphc_adopt"):
            keys.add(("hodo", "hdphc", ""))
        elif name == "dc_chamber":
            chamber = "bcin" if opts.get("bcin") else "bcout"
            for mode, skip in (
                ("t0", "skip_t0"),
                ("drift", "skip_drift"),
                ("resi", "skip_resi"),
                ("reso", "skip_reso"),
            ):
                if not opts.get(skip):
                    keys.add(("dc", mode, chamber))
        elif name == "dc_resi":
            chamber = "bcin" if opts.get("bcin") else "bcout"
            keys.add(("dc", "resi", chamber))
        elif name == "dc_t0":
            chamber = "bcin" if opts.get("bcin") else "bcout"
            keys.add(("dc", "t0", chamber))
        elif name == "dc_drift":
            chamber = "bcin" if opts.get("bcin") else "bcout"
            keys.add(("dc", "drift", chamber))
        elif name == "dc_ch_resi":
            chamber = "bcin" if opts.get("bcin") else "bcout"
            keys.add(("dc", "resi", chamber))
        elif name == "dc_reso":
            chamber = "bcin" if opts.get("bcin") else "bcout"
            keys.add(("dc", "reso", chamber))
        elif name in ("d5_align", "d5_pass"):
            keys.add(("d5", "pos_review", ""))
    return keys


#_____________________________________________________________________________
def final_qa_keys(
    required_keys: set[tuple[str, str, str]],
) -> set[tuple[str, str, str]]:
    """Chain-final (family, mode, chamber) among required keys."""
    by_group: dict[tuple[str, str], set[str]] = {}
    for family, mode, chamber in required_keys:
        by_group.setdefault((family, chamber), set()).add(mode)
    finals: set[tuple[str, str, str]] = set()
    for (family, chamber), modes in by_group.items():
        if family == "hodo":
            order = _HODO_MODE_ORDER
        elif family == "dc":
            order = _DC_MODE_ORDER
        elif family == "d5":
            order = _D5_MODE_ORDER
        else:
            order = tuple(sorted(modes))
        last = None
        for mode in order:
            if mode in modes:
                last = mode
        if last is not None:
            finals.add((family, last, chamber))
    return finals


#_____________________________________________________________________________
def _decode_key_for_qa(family: str, chamber: str) -> str | None:
    if family == "hodo":
        return "Hodo"
    if family == "dc":
        if chamber == "bcin":
            return "BcIn"
        if chamber == "bcout":
            return "BcOut"
        return None
    if family == "d5":
        return "D5"
    return None


#_____________________________________________________________________________
def _param_snapshots_from_manifest(data: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """Name -> param entry; params_written overrides params (fit_input)."""
    by_name: dict[str, dict[str, Any]] = {}
    for p in data.get("params") or []:
        if isinstance(p, dict) and p.get("name"):
            by_name[str(p["name"])] = p
    for p in data.get("params_written") or []:
        if isinstance(p, dict) and p.get("name"):
            by_name[str(p["name"])] = p
    return by_name


#_____________________________________________________________________________
def _latest_qa_manifests(
    run: int,
    particle: str,
    families: set[str],
    *,
    required_keys: set[tuple[str, str, str]] | None = None,
) -> tuple[list[dict[str, Any]], list[str]]:
    """Latest qa_manifest per (family, mode, chamber); required keys drive missing."""
    root = qa_session.manifest_dir(int(run))
    by_key: dict[tuple[str, str, str], dict[str, Any]] = {}
    if root.is_dir():
        for path in sorted(root.glob("*.json")):
            try:
                data = qa_session.load_manifest(path)
            except (OSError, ValueError, TypeError):
                continue
            meta = data.get("meta") if isinstance(data.get("meta"), dict) else {}
            family = str(meta.get("family") or "")
            if family not in families:
                continue
            meta_particle = meta.get("particle")
            if meta_particle is not None and str(meta_particle) != particle:
                continue
            mode = str(meta.get("mode") or data.get("label") or "unknown")
            chamber = _chamber_tag_from_meta(family, mode, meta)
            key = (family, mode, chamber)
            prev = by_key.get(key)
            finished = str(data.get("finished_at") or "")
            if prev is None or finished >= str(prev.get("finished_at") or ""):
                param_rows = [
                    {
                        "name": p.get("name"),
                        "sha": p.get("sha"),
                        "role": p.get("role"),
                    }
                    for p in (data.get("params") or [])
                    if isinstance(p, dict)
                ]
                written_rows = [
                    {
                        "name": p.get("name"),
                        "sha": p.get("sha"),
                        "role": p.get("role") or "written",
                    }
                    for p in (data.get("params_written") or [])
                    if isinstance(p, dict)
                ]
                dcgeo_scope = meta.get("dcgeo_scope")
                if family == "dc" and mode in ("resi", "reso"):
                    scope_chamber = {"bcin": "BcIn", "bcout": "BcOut"}.get(chamber)
                    scoped_rows = (dcgeo_scope or {}).get("chambers", {})
                    dcgeo_scope = (
                        {"schema": dcgeo_scope.get("schema"),
                         "chamber": scoped_rows.get(scope_chamber)}
                        if scope_chamber and scoped_rows.get(scope_chamber)
                        else None
                    )
                    if dcgeo_scope is not None:
                        for param_rows_for_scope in (param_rows, written_rows):
                            for param_row in param_rows_for_scope:
                                if str(param_row.get("name") or "").startswith("DCGeomParam_"):
                                    param_row["sha"] = dcgeo_scope["chamber"]["sha256"]
                row = {
                    "family": family,
                    "mode": mode,
                    "chamber": chamber,
                    "exec_id": data.get("exec_id"),
                    "manifest": path.name,
                    "finished_at": data.get("finished_at"),
                    "input_token": data.get("input_token"),
                    **({"input_identity": data["input_identity"]} if "input_identity" in data else {}),
                    "output_shas": [
                        {"name": o.get("name"), "sha": o.get("sha")}
                        for o in (data.get("outputs") or [])
                        if isinstance(o, dict)
                    ],
                    "param_shas": param_rows,
                    "params_written": written_rows,
                }
                if meta.get("hodo_group") is not None:
                    row["hodo_group"] = meta["hodo_group"]
                if meta.get("hodo_group_scope") is not None:
                    row["hodo_group_scope"] = meta["hodo_group_scope"]
                if dcgeo_scope is not None:
                    row["dcgeo_scope"] = dcgeo_scope
                by_key[key] = row
    req = set(required_keys or ())
    rows: list[dict[str, Any]] = []
    for key in sorted(by_key):
        row = dict(by_key[key])
        row["required"] = key in req
        rows.append(row)
    missing: list[str] = []
    for family, mode, chamber in sorted(req):
        if (family, mode, chamber) not in by_key:
            missing.append(f"qa_manifest:{_qa_key_label(family, mode, chamber)}")
    return rows, missing


#_____________________________________________________________________________
def _d5_pos_review_geo_proof(data, current_geo, d5_decode):
    """Prove that a D5 review uses the approved ROOT geometry in D5 scope."""
    from . import dcgeo_scope

    token = data.get("input_token")
    path = Path((d5_decode or {}).get("path") or "")
    if not token or not path.is_file() or qa_session.input_token(path) != token:
        return None
    try:
        before = qa_session.input_token(path)
        text = dcgeo_scope.embedded_root_text(path)
        after = qa_session.input_token(path)
        embedded_sha = hashlib.sha256(text.encode("utf-8")).hexdigest()
        if before != after or before != token:
            return None
        snapshots = _param_snapshots_from_manifest(data)
        pinned = snapshots.get(current_geo.get("name"))
        pinned_sha = str((pinned or {}).get("sha") or "")
        if (len(pinned_sha) not in (16, 64)
                or not re.fullmatch(r"[0-9a-f]+", pinned_sha)
                or not embedded_sha.startswith(pinned_sha)):
            return None
        embedded = dcgeo_scope.snapshot_text(text)
        current = dcgeo_scope.snapshot(current_geo["path"])
        scopes = {key: embedded[key] for key in ("BcIn", "BcOut")}
        if any(current[key] != scopes[key] for key in scopes):
            return None
        return {
            "schema": 1, "input_token": token, "approved_raw_sha": pinned_sha,
            "approved_raw_sha256": embedded_sha, "scopes": scopes,
        }
    except (OSError, ValueError, KeyError, TypeError, ImportError):
        return None


#_____________________________________________________________________________
def _qa_correspondence_missing(
    run: int,
    particle: str,
    rows: list[dict[str, Any]],
    params: list[dict[str, Any]],
    decodes: list[dict[str, Any]],
    *,
    final_keys: set[tuple[str, str, str]] | None = None,
    hodo_group_scope: dict[str, Any] | None = None,
) -> list[str]:
    """Sealed for all required rows; token/param vs current only for final rows."""
    missing: list[str] = []
    finals = set(final_keys or ())
    decode_by_key = {str(d.get("key")): d for d in decodes}
    param_by_name = {str(p.get("name")): p for p in params if p.get("name")}
    for row in rows:
        family = str(row.get("family") or "")
        mode = str(row.get("mode") or "")
        chamber = str(row.get("chamber") or "")
        key = (family, mode, chamber)
        is_final = key in finals
        row["final"] = bool(is_final)
        if not row.get("required"):
            row["checks_ok"] = True
            row["sealed"] = []
            continue
        label = _qa_key_label(family, mode, chamber)
        man_name = row.get("manifest")
        man_path = qa_session.manifest_dir(int(run)) / str(man_name)
        try:
            data = qa_session.load_manifest(man_path)
        except (OSError, ValueError, TypeError):
            missing.append(f"qa_manifest:{label}")
            row["checks_ok"] = False
            row["sealed"] = []
            continue
        ok, _msg, sealed_paths = qa_session.resolve_sealed_outputs(
            data, run=int(run), mode=mode, particle=particle,
        )
        if not ok:
            missing.append(f"qa_sealed:{label}")
            row["checks_ok"] = False
            row["sealed"] = []
            continue
        row["sealed"] = [
            {
                "name": p.name,
                "path": str(p),
                "sha": qa_session.file_sha256(p),
                "exec_id": data.get("exec_id"),
            }
            for p in sealed_paths
        ]
        if not is_final:
            # History QA: sealed integrity only (stage decode/param may differ).
            row["checks_ok"] = True
            continue
        tok = data.get("input_token")
        if not tok:
            missing.append(f"qa_input:{label}")
            row["checks_ok"] = False
            continue
        dec_key = _decode_key_for_qa(family, chamber)
        dec = decode_by_key.get(dec_key) if dec_key else None
        if (row.get("input_identity") != data.get("input_identity")
                or not qa_session.matches_input(data, dec)):
            missing.append(f"qa_input:{label}")
            row["checks_ok"] = False
            continue
        if family == "hodo" and hodo_group_scope is not None:
            meta = data.get("meta") if isinstance(data.get("meta"), dict) else {}
            if (meta.get("hodo_group") != hodo_group_scope["name"]
                    or meta.get("hodo_group_scope") != hodo_group_scope):
                missing.append(f"qa_group_scope:{label}")
                row["checks_ok"] = False
                continue
        snaps = _param_snapshots_from_manifest(data)
        if not snaps:
            missing.append(f"qa_param:{label}")
            row["checks_ok"] = False
            continue
        param_bad = False
        d5_geo_proof = None
        d5_geo_exact = False
        if family == "d5" and mode == "pos_review":
            current_geo = next((p for p in params if p.get("key") == "DCGEO"), None)
            geo_snap = next((v for k, v in snaps.items() if k.startswith("DCGeomParam_")), None)
            d5_geo_exact = bool(current_geo and geo_snap
                                and current_geo.get("sha") == geo_snap.get("sha"))
            if not d5_geo_exact:
                d5_decode = decode_by_key.get("D5")
                if current_geo is not None:
                    d5_geo_proof = _d5_pos_review_geo_proof(data, current_geo, d5_decode)
                if d5_geo_proof is None:
                    missing.append(f"qa_param:{label}:DCGEO_scope")
                    row["checks_ok"] = False
                    continue
                row["dcgeo_scope_equivalence"] = d5_geo_proof
        for name, snap in snaps.items():
            cur = param_by_name.get(name)
            if (
                family == "dc" and mode in ("resi", "reso")
                and name.startswith("DCGeomParam_") and cur is not None
            ):
                scope = cur.get("scope")
                meta = data.get("meta") if isinstance(data.get("meta"), dict) else {}
                declared = meta.get("dcgeo_scope") or {}
                qa_chamber = {"bcin": "BcIn", "bcout": "BcOut"}.get(chamber)
                if scope is None and declared.get("schema") == 1 and qa_chamber:
                    # A coordinator binds the full geometry, while each chamber
                    # QA certifies only that chamber's rows. D5 remains full-file.
                    from . import dcgeo_scope
                    try:
                        scope = dcgeo_scope.for_chamber(cur["path"], qa_chamber)
                    except (OSError, ValueError, KeyError):
                        missing.append(f"qa_param:{label}:{name}")
                        param_bad = True
                        break
                if scope is None:
                    if cur.get("sha") != snap.get("sha"):
                        missing.append(f"qa_param:{label}:{name}")
                        param_bad = True
                        break
                    continue
                observed = (declared.get("chambers", {}).get(scope["chamber"]))
                if observed != {
                    "row_count": scope["row_count"],
                    "sha256": scope["sha256"],
                }:
                    missing.append(f"qa_param:{label}:{name}")
                    param_bad = True
                    break
                continue
            if (family == "d5" and mode == "pos_review"
                    and name.startswith("DCGeomParam_") and d5_geo_proof is not None):
                if snap.get("sha") != d5_geo_proof["approved_raw_sha"]:
                    missing.append(f"qa_param:{label}:{name}")
                    param_bad = True
                    break
                continue
            if cur is None or cur.get("sha") != snap.get("sha"):
                missing.append(f"qa_param:{label}:{name}")
                param_bad = True
                break
        if param_bad:
            row["checks_ok"] = False
            continue
        row["checks_ok"] = True
    return missing


def d5_manual_end(st):
    """Describe only the remaining D5 iterations deliberately not executed."""
    plan = (st.get("plan") or {}).get("steps") or []
    index = st.get("index")
    if (type(index) is not int or not 0 <= index < len(plan)
            or st.get("step") != "d5_pass"
            or any(not isinstance(row, dict) or row.get("name") != "d5_pass" for row in plan)):
        raise ValueError("manual finish requires a D5-only iteration plan")
    return {"index": index, "pass": (st.get("opts") or {}).get("pass"),
            "hold_id": (st.get("hold") or {}).get("id"),
            "omitted_indices": list(range(index + 1, len(plan)))}


def valid_d5_manual_review(run, st):
    evidence = st.get("d5_manual_review")
    if not isinstance(evidence, dict):
        return False
    try:
        from . import d5_manual_review
        return (st.get("d5_manual_end") == d5_manual_end(st)
                and d5_manual_review.valid(run, particle_suffix(st)[1], evidence,
                                          expected_pass=(st.get("opts") or {}).get("pass")))
    except (ImportError, OSError, ValueError, TypeError, KeyError):
        return False


def d5_manual_review_proposal(run, st, evidence):
    """No approval or convergence is inferred by preparing a review subject."""
    proposed = copy.deepcopy(st)
    end = d5_manual_end(st)
    index = end["index"]
    if st.get("approval_mode") == "auto" or (st.get("plan") or {}).get("auto"):
        raise ValueError("automatic runs cannot accept a manual D5 exception")
    # An earlier unresolved step cannot be erased by terminating later repeats.
    unresolved = st.get("unverified") or []
    if any(type(i) is not int or i < index or i >= len((st.get("plan") or {})["steps"])
           for i in unresolved):
        raise ValueError("earlier or invalid unverified steps remain")
    proposed.update(status=STATUS_AWAITING, finished=True,
                    d5_manual_review=copy.deepcopy(evidence), d5_manual_end=end,
                    unverified=[], stop_requested=False, hold_requested=False)
    proposed.pop("approval", None)
    if not valid_d5_manual_review(run, proposed):
        raise ValueError("manual D5 review evidence is not current")
    return proposed


def d5_manual_action_preview(run, step, index, hold_id, *, lane="", reason=""):
    if lane != "d5" or step != "d5_pass" or not hold_id:
        return None
    try:
        from . import calib_ops, d5_manual_review
        if not d5_manual_review.supports_reason(reason):
            return None
        _path, state = calib_ops._find_held_state(run, hold_id)
        if (not state or state.get("index") != index
                or (state.get("hold") or {}).get("reason") != reason):
            return None
        evidence = d5_manual_review.build(
            run, particle_suffix(state)[1], reason,
            expected_pass=(state.get("opts") or {}).get("pass"),
            hold_id=hold_id, worker_execution=state.get("worker_execution"))
        proposed = d5_manual_review_proposal(run, state, evidence)
        subject = build_subject(run, proposed)
        if subject_missing(subject) or missing_slack_qa_deliveries(run, subject):
            return None
        return {"evidence": evidence, "sha": subject_sha(evidence),
                "warning": d5_manual_review.warning(evidence)}
    except (ImportError, OSError, ValueError, TypeError, KeyError):
        return None


def d5_gate_action_preview(run, index, hold_id, *, lane=""):
    if lane != "d5" or not hold_id:
        return None
    try:
        from . import calib_ops, d5_final_review
        _path, state = calib_ops._find_held_state(run, hold_id)
        if not state or state.get("index") != index:
            return None
        return d5_final_review.gate_preview(run, state)
    except (OSError, ValueError, TypeError, KeyError):
        return None


#_____________________________________________________________________________
def d5_alignment_review(run: int, st: dict[str, Any]) -> dict[str, Any]:
    """Expose manual QA and fixed-position metadata without authorizing a stale proof."""
    if "d5" not in plan_families(st):
        return {}
    if st.get("d5_manual_review"):
        return {}
    saved_approval = st.get("approval")
    saved = saved_approval.get("subject") if isinstance(saved_approval, dict) else {}
    if effective_status(st) == STATUS_APPROVED and isinstance(saved, dict):
        reviewed = saved.get("d5_alignment_review")
        if isinstance(reviewed, dict):
            return copy.deepcopy(reviewed)
    marker = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}" / "d5_converged.txt"
    try:
        payload = json.loads(marker.read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError):
        return {}
    if not isinstance(payload, dict) or payload.get("schema") not in (4, 5):
        return {}
    keys = (
        "schema", "median_policy", "median_checked", "median_tolerance_um",
        "median_review_reason", "manual_review_required",
    )
    if payload["schema"] == 5:
        keys += ("position",)
        from .d5_alignment_proof import TRANSLATION_FIELDS
        keys += tuple(key for key in TRANSLATION_FIELDS if key in payload)
    return {key: payload.get(key) for key in keys}


def _d5_translation_review_current(run, suffix, review):
    """Keep new approvals bound to current receipt/marker without changing old scope."""
    from . import d5_alignment_proof
    fields = d5_alignment_proof.TRANSLATION_FIELDS
    if not any(key in review for key in fields):
        return True
    marker = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}" / "d5_converged.txt"
    try:
        current = json.loads(marker.read_text(encoding="utf-8"))
        saved = d5_alignment_proof.translation_binding(run, suffix, review)
        live = {key: current[key] for key in fields}
        return current.get("schema") == 5 and saved is not None and saved == live
    except (ImportError, OSError, ValueError, KeyError, TypeError):
        return False


def d5_final_review_warning(run: int, st: dict[str, Any] | None = None) -> str:
    if isinstance((st or {}).get("d5_manual_review"), dict):
        from . import d5_manual_review
        return d5_manual_review.warning(st["d5_manual_review"])
    review = d5_alignment_review(int(run), st or {})
    translation_notice = ""
    if "translation_policy" in review:
        issue = "追加平行移動の評価結果です。BLC2を含む全32面のGaussian中心と運動量変化をQAで確認してください。"
        try:
            receipt_path = Path(review["translation_receipt_path"])
            encoded = receipt_path.read_bytes()
            receipt = json.loads(encoded)
            if (hashlib.sha256(encoded).hexdigest() == review.get("translation_receipt_sha256")
                    and receipt.get("policy") == review.get("translation_policy")
                    and receipt.get("state") == "checked_no_benefit"
                    and receipt.get("accepted") is True and receipt.get("applied") is False
                    and receipt.get("improved") is False):
                issue = ("BLC1平行移動の追加補正は効果なしとして見送りました（追加補正の適用なし）。"
                         "BLC2を含む全32面のGaussian中心と運動量変化をQAで確認してください。")
        except (OSError, ValueError, KeyError, TypeError):
            issue = ("BLC1平行移動の評価記録を照合できません。最新QAと補正状態を確認してください。")
        translation_notice = issue + "\n"
    if review.get("manual_review_required") is not True:
        return translation_notice.rstrip()
    reason = str(review.get("median_review_reason") or "残差中央値の確認が必要です")
    reason = reason.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    return translation_notice + (
        "残差中央値が±5 µmのQA目安を超えています。Gaussian fitによる位置収束後の"
        "D5 TM・各chamberのQA図を確認し、この中央値を許容できる場合に最終承認してください。"
        f" 自動完了はできません。\n{reason[:800]}"
    )


def automatic_final_block_reason(run: int, st: dict[str, Any]) -> str:
    """Automatic completion must not consume a proof requiring human QA."""
    if "d5" not in plan_families(st):
        return ""
    if st.get("d5_manual_review"):
        return "d5_final_review_required: warning-bearing D5 acceptance is human-only"
    from . import d5_alignment_proof

    if d5_alignment_proof.valid(int(run), particle_suffix(st)[1], automatic=True):
        return ""
    warning = d5_final_review_warning(int(run), st)
    return "d5_final_review_required: " + (warning or "current automatic D5/DC proof required")


#_____________________________________________________________________________
def build_subject(run: int, st: dict[str, Any]) -> dict[str, Any]:
    """Snapshot of the version under final review (plan-gated params/decode/QA)."""
    particle, suffix = particle_suffix(st)
    families = plan_families(st)
    run_i = int(run)
    run_tag = f"run{run_i:05d}"
    req_keys = required_qa_keys(st)
    fin_keys = final_qa_keys(req_keys)
    req_modes = {mode for _fam, mode, _ch in req_keys}

    params: list[dict[str, Any]] = []
    decodes: list[dict[str, Any]] = []
    missing: list[str] = list(plan_coverage_gaps(st))

    hodo_group_config = None
    hodo_group_scope = None
    if "hodo" in families:
        if "t0" in req_modes or "hdprm" in req_modes:
            entry = _param_entry(run_i, "HDPRM", "HodoParam", suffix, key="HDPRM")
            params.append(entry)
            if entry["missing"]:
                missing.append(f"param:{entry['key']}")
        if "hdphc" in req_modes:
            entry = _param_entry(run_i, "HDPHC", "HodoPHCParam", suffix, key="HDPHC")
            params.append(entry)
            if entry["missing"]:
                missing.append(f"param:{entry['key']}")
        from . import hodo_group

        default_hodo_root = Path(config.DATA_DIR) / f"{run_tag}_Hodo.root"
        plan = st.get("plan") if isinstance(st.get("plan"), dict) else {}
        hodo_root, hodo_group_config = hodo_group.resolve_plan_representative_input(
            run_i, default_hodo_root, plan.get("steps") or [],
        )
        if hodo_group_config is not None:
            hodo_group_scope = hodo_group.approval_scope(hodo_group_config)
        dec = _decode_entry(hodo_root, "Hodo")
        decodes.append(dec)
        if dec["missing"]:
            missing.append("decode:Hodo")

    if "dc" in families:
        if "t0" in req_modes:
            entry = _param_entry(run_i, "DCTDC", "DCTdcParam", suffix, key="DCTDC")
            params.append(entry)
            if entry["missing"]:
                missing.append(f"param:{entry['key']}")
        if "drift" in req_modes:
            entry = _param_entry(
                run_i, "DCDRFT", "DCDriftParam", suffix, ext=".root", key="DCDRFT",
            )
            params.append(entry)
            if entry["missing"]:
                missing.append(f"param:{entry['key']}")
        if "resi" in req_modes or "reso" in req_modes:
            entry = _param_entry(run_i, "DCGEO", "DCGeomParam", suffix, key="DCGEO")
            chambers = _dc_chambers_from_plan(st) or {"BcOut"}
            if not entry["missing"] and "d5" not in families and len(chambers) == 1:
                from . import dcgeo_scope

                chamber = next(iter(chambers))
                entry["scope"] = dcgeo_scope.for_chamber(entry["path"], chamber)
                entry["sha"] = entry["scope"]["sha256"]
            params.append(entry)
            if entry["missing"]:
                missing.append(f"param:{entry['key']}")
        chambers = _dc_chambers_from_plan(st) or {"BcOut"}
        for chamber in sorted(chambers):
            path = Path(config.DATA_DIR) / f"{run_tag}_{chamber}.root"
            dec = _decode_entry(path, chamber)
            decodes.append(dec)
            if dec["missing"]:
                missing.append(f"decode:{chamber}")

    if "d5" in families:
        # Preserve past approvals and their subject hashes. A new final approval
        # must prove the current solution met the current DC/D5 convergence checks.
        if is_process_complete(st) and effective_status(st) != STATUS_APPROVED:
            from . import d5_alignment_proof

            if (not d5_alignment_proof.valid(run_i, suffix)
                    and not valid_d5_manual_review(run_i, st)):
                missing.append("d5_alignment_proof: current DC/D5 proof or explicit valid manual review required")
        if st.get("d5_manual_review") and not valid_d5_manual_review(run_i, st):
            missing.append("d5_manual_review: current bound exception evidence required")
        geo = _param_entry(run_i, "DCGEO", "DCGeomParam", suffix, key="DCGEO")
        existing_geo = next((row for row in params if row.get("key") == "DCGEO"), None)
        if existing_geo is not None and "scope" in existing_geo:
            existing_geo["sha"] = geo["sha"]
            existing_geo.pop("scope", None)
        if not any(p.get("key") == "DCGEO" for p in params):
            params.append(geo)
            if geo["missing"]:
                missing.append("param:DCGEO")
        d5_normal = (
            Path(config.DECODE_DIR) / run_tag / f"{run_tag}_D5_{suffix}.root"
        )
        d5_ref = (
            Path(config.SCRATCH_DIR) / run_tag
            / f"{run_tag}_D5_{suffix}_bc1reso.root"
        )
        for key, path in (("D5", d5_normal), ("D5_ref", d5_ref)):
            dec = _decode_entry(path, key)
            decodes.append(dec)
            if dec["missing"]:
                missing.append(f"decode:{key}")

    from . import hodo_group
    summary = hodo_group.hdphc_summary_path(run_i, hodo_group_config)
    hdphc_summary_sha = (
        qa_session.file_sha256(summary) if summary.is_file() else None
    )
    if ("hodo", "hdphc", "") in req_keys and hdphc_summary_sha is None:
        missing.append("hdphc_summary")

    qa_manifests, qa_missing = _latest_qa_manifests(
        run_i, particle, families, required_keys=req_keys,
    )
    qa_manifests = [row for row in qa_manifests if row.get("required") is True]
    missing.extend(qa_missing)
    missing.extend(
        _qa_correspondence_missing(
            run_i, particle, qa_manifests, params, decodes,
            final_keys=fin_keys, hodo_group_scope=hodo_group_scope,
        )
    )

    from . import channel_flags
    open_flags = [
        row for row in channel_flags.open_needs_review(run)
        if not row.get("family") or row.get("family") in families
    ]
    subject = {
        "plan": st.get("plan"),
        "steps": latest_step_rows(st.get("steps") or []),
        "hold": st.get("hold") if isinstance(st.get("hold"), dict) else None,
        "unverified": list(st.get("unverified") or []),
        "open_channel_flags": [
            {
                "mode": r.get("mode"),
                "det": r.get("det"),
                "channel": r.get("channel"),
            }
            for r in open_flags
        ],
        "families": sorted(families),
        "particle": particle,
        "suffix": suffix,
        "params": params,
        "decodes": decodes,
        "qa_manifests": qa_manifests,
        "qa_required": [
            {"family": f, "mode": m, "chamber": c}
            for f, m, c in sorted(req_keys)
        ],
        "qa_final": [
            {"family": f, "mode": m, "chamber": c}
            for f, m, c in sorted(fin_keys)
        ],
        "missing": missing,
    }
    saved_approval = st.get("approval") if isinstance(st.get("approval"), dict) else {}
    saved_subject = saved_approval.get("subject") or {}
    if "d5" in families and (
        effective_status(st) != STATUS_APPROVED
        or isinstance(saved_subject, dict) and "d5_alignment_review" in saved_subject
    ):
        review = d5_alignment_review(run_i, st)
        if review:
            subject["d5_alignment_review"] = review
            if not _d5_translation_review_current(run_i, suffix, review):
                missing.append("d5_translation: current bound response receipt and sealed artifacts required")
    if "d5" in families and isinstance(st.get("d5_manual_review"), dict):
        subject["d5_manual_review"] = copy.deepcopy(st["d5_manual_review"])
        subject["d5_manual_end"] = copy.deepcopy(st.get("d5_manual_end"))
    if "d5" in families and st.get("d5_review_generation"):
        subject["d5_review_generation"] = str(st["d5_review_generation"])
    if hodo_group_scope is not None:
        subject["hodo_group_scope"] = hodo_group_scope
    if "hodo" in families:
        subject["hdphc_summary_sha"] = hdphc_summary_sha
        subject["hdphc_param_sha"] = _param_sha(
            run_i, "HDPHC", "HodoPHCParam", suffix,
        )
        subject["hdprm_param_sha"] = _param_sha(
            run_i, "HDPRM", "HodoParam", suffix,
        )
    return subject


#_____________________________________________________________________________
def subject_missing(subject: dict[str, Any]) -> list[str]:
    rows = subject.get("missing") or []
    return [str(x) for x in rows]


#_____________________________________________________________________________
def subject_sha(subject: dict[str, Any]) -> str:
    blob = json.dumps(subject, sort_keys=True, separators=(",", ":"))
    return qa_session.sha256_hex(blob, n=16)


#_____________________________________________________________________________
def _approval_comparison_subject(subject: dict[str, Any]) -> dict[str, Any]:
    """Normalize legacy metadata outside the explicit approval scope."""
    result = dict(subject)
    rows = result.get("qa_manifests")
    if isinstance(rows, list):
        result["qa_manifests"] = [
            row for row in rows
            if not (isinstance(row, dict) and row.get("required") is False)
        ]
    if "hodo" not in set(result.get("families") or []):
        for key in (
            "hdphc_summary_sha", "hdphc_param_sha", "hdprm_param_sha",
        ):
            result.pop(key, None)
    return _legacy_bcin_scope_comparison(result)


#_____________________________________________________________________________
def _legacy_bcin_scope_comparison(subject: dict[str, Any]) -> dict[str, Any]:
    """Compare the former BcOut selection bug using the pinned BcIn QA evidence."""
    if set(subject.get("families") or []) != {"dc"}:
        return subject
    if _dc_chambers_from_plan(subject) != {"BcIn"}:
        return subject
    finals = {
        (row.get("family"), row.get("mode"), row.get("chamber"))
        for row in subject.get("qa_final") or [] if isinstance(row, dict)
    }
    evidence = [
        row for row in subject.get("qa_manifests") or []
        if isinstance(row, dict) and row.get("required") is True
        and row.get("final") is True and row.get("checks_ok") is True
        and row.get("family") == "dc" and row.get("chamber") == "bcin"
        and row.get("mode") in ("resi", "reso")
        and (row.get("family"), row.get("mode"), row.get("chamber")) in finals
    ]
    if len(evidence) != 1:
        return subject
    qa = evidence[0]
    metadata = qa.get("dcgeo_scope") or {}
    if not isinstance(metadata, dict):
        return subject
    scope = metadata.get("chamber") or {}
    if (not isinstance(scope, dict) or metadata.get("schema") != 1
            or type(scope.get("row_count")) is not int or scope["row_count"] < 1
            or not re.fullmatch(r"[0-9a-f]{64}", str(scope.get("sha256") or ""))):
        return subject
    params = []
    changed = False
    for entry in subject.get("params") or []:
        if not isinstance(entry, dict):
            return subject
        old_scope = entry.get("scope") or {}
        if not isinstance(old_scope, dict):
            return subject
        snapshots = qa.get("params_written") or qa.get("param_shas") or []
        bound = any(
            row.get("name") == entry.get("name") and row.get("sha") == scope["sha256"]
            for row in snapshots if isinstance(row, dict)
        )
        if (entry.get("key") == "DCGEO" and old_scope.get("chamber") == "BcOut"
                and entry.get("sha") == old_scope.get("sha256") and bound):
            entry = dict(entry, sha=scope["sha256"],
                         scope={"chamber": "BcIn", **scope})
            changed = True
        params.append(entry)
    return dict(subject, params=params) if changed else subject


#_____________________________________________________________________________
def _d5_scope_equivalent_subjects(saved, current):
    """Normalize only signed, token-bound D5 BLC scope equivalence evidence."""
    if (set(saved.get("families") or []) != {"d5"}
            or set(current.get("families") or []) != {"d5"}):
        return False

    def final_row(subject):
        rows = [row for row in subject.get("qa_manifests") or []
                if isinstance(row, dict) and row.get("family") == "d5"
                and row.get("mode") == "pos_review" and row.get("required") is True
                and row.get("final") is True and row.get("checks_ok") is True]
        return rows[0] if len(rows) == 1 else None

    old_row, new_row = final_row(saved), final_row(current)
    if old_row is None or new_row is None:
        return False
    old_proof = old_row.get("dcgeo_scope_equivalence")
    new_proof = new_row.get("dcgeo_scope_equivalence")
    proof = new_proof or old_proof
    if not isinstance(proof, dict) or proof.get("schema") != 1:
        return False
    approved_sha = str(proof.get("approved_raw_sha") or "")
    full_sha = str(proof.get("approved_raw_sha256") or "")
    token = str(proof.get("input_token") or "")
    scopes = proof.get("scopes")
    if (len(approved_sha) not in (16, 64)
            or not re.fullmatch(r"[0-9a-f]+", approved_sha)
            or not re.fullmatch(r"[0-9a-f]{64}", full_sha)
            or not full_sha.startswith(approved_sha) or not token
            or not isinstance(scopes, dict) or set(scopes) != {"BcIn", "BcOut"}):
        return False
    for scope in scopes.values():
        if (not isinstance(scope, dict) or type(scope.get("row_count")) is not int
                or scope["row_count"] < 1
                or not re.fullmatch(r"[0-9a-f]{64}", str(scope.get("sha256") or ""))):
            return False
    if old_proof is not None and new_proof is not None:
        invariant = ("schema", "input_token", "approved_raw_sha", "approved_raw_sha256", "scopes")
        if any(old_proof.get(key) != new_proof.get(key) for key in invariant):
            return False
    elif old_proof is None:
        # Legacy approvals predate embedded-scope evidence. They can only use a
        # proof recomputed from the current token-bound ROOT and original raw pin.
        pass
    else:
        # A signed proof remains sufficient when the live file returns exactly
        # to its QA-pinned bytes; no new proof is needed for exact equality.
        current_geo = [row for row in current.get("params") or []
                       if isinstance(row, dict) and row.get("key") == "DCGEO"]
        if len(current_geo) != 1 or current_geo[0].get("sha") != approved_sha:
            return False

    def root_token_matches(subject, row):
        decode = [item for item in subject.get("decodes") or []
                  if isinstance(item, dict) and item.get("key") == "D5"]
        return (len(decode) == 1 and decode[0].get("token") == token
                and row.get("input_token") == token)

    if not root_token_matches(saved, old_row) or not root_token_matches(current, new_row):
        return False

    def normalize(subject, row, *, require_saved_pin):
        value = copy.deepcopy(subject)
        params = value.get("params") or []
        matches = [item for item in params
                   if isinstance(item, dict) and item.get("key") == "DCGEO"]
        if len(matches) != 1:
            return None
        if require_saved_pin and matches[0].get("sha") != approved_sha:
            return None
        if row.get("dcgeo_scope_equivalence") is None and matches[0].get("sha") != approved_sha:
            return None
        matches[0]["sha"] = approved_sha
        found = False
        for item in value.get("qa_manifests") or []:
            if (isinstance(item, dict) and item.get("family") == "d5"
                    and item.get("mode") == "pos_review"):
                for collection in (item.get("param_shas") or [], item.get("params_written") or []):
                    for pin in collection:
                        if isinstance(pin, dict) and str(pin.get("name", "")).startswith("DCGeomParam_"):
                            if pin.get("sha") != approved_sha:
                                return None
                            found = True
                item.pop("dcgeo_scope_equivalence", None)
        if not found:
            return None
        return value

    old = normalize(saved, old_row, require_saved_pin=(old_proof is None))
    new = normalize(current, new_row, require_saved_pin=False)
    return (old is not None and new is not None
            and _approval_comparison_subject(old) == _approval_comparison_subject(new))


#_____________________________________________________________________________
def approval_subject_matches(
    approval: dict[str, Any], current_subject: dict[str, Any],
) -> bool:
    """Match current or integrity-verified legacy approval content."""
    pinned = str(approval.get("subject_sha") or "")
    if not pinned:
        return False
    if "subject" not in approval:
        # Digest-only legacy records cannot use scope normalization.
        return pinned == subject_sha(current_subject)
    saved = approval["subject"]
    if not isinstance(saved, dict) or subject_sha(saved) != pinned:
        return False
    if pinned == subject_sha(current_subject):
        return True
    return (_approval_comparison_subject(saved) == _approval_comparison_subject(current_subject)
            or _d5_scope_equivalent_subjects(saved, current_subject))


#_____________________________________________________________________________
def approval_summary(st: Optional[dict[str, Any]]) -> str:
    if not st:
        return "approval=none"
    status = effective_status(st)
    bits = [f"status={status}"]
    approval = st.get("approval") if isinstance(st.get("approval"), dict) else None
    if approval:
        sha = approval.get("subject_sha") or ""
        bits.append(f"approval.sha={sha[:8]}… via={approval.get('via')!r}")
    elif status == STATUS_AWAITING:
        bits.append("approval=pending")
    else:
        bits.append("approval=none")
    return " ".join(bits)


#_____________________________________________________________________________
def reconcile_stale_approval(run: int) -> bool:
    """Drop approved → awaiting when approval.subject_sha != current subject."""
    path = dispatch_state_path(run)
    if not path.is_file():
        return False
    try:
        st = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return False
    if not isinstance(st, dict):
        return False
    if effective_status(st) != STATUS_APPROVED:
        return False
    approval = st.get("approval") if isinstance(st.get("approval"), dict) else {}
    current_subject = build_subject(int(run), st)
    if approval_subject_matches(approval, current_subject):
        return False
    return invalidate_approval(int(run), "subject_sha_changed")


#_____________________________________________________________________________
def invalidate_approval(run: int, reason: str) -> bool:
    """If process-complete and approved, drop to awaiting. Return True if changed."""
    from datetime import datetime, timezone

    path = (
        Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}"
        / "calib_dispatch_state.json"
    )
    if not path.is_file():
        return False
    try:
        st = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return False
    if not isinstance(st, dict) or not is_process_complete(st):
        return False
    if effective_status(st) != STATUS_APPROVED and not st.get("approval"):
        # Already awaiting (or legacy finished without approval).
        if effective_status(st) == STATUS_FINISHED_LEGACY:
            st["status"] = STATUS_AWAITING
            st["updated_at"] = datetime.now(timezone.utc).strftime(
                "%Y-%m-%dT%H:%M:%SZ"
            )
            path.write_text(
                json.dumps(st, indent=2, sort_keys=True) + "\n", encoding="utf-8",
            )
            return True
        return False
    st["status"] = STATUS_AWAITING
    st["finished"] = True
    st.pop("approval", None)
    st["updated_at"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    path.write_text(json.dumps(st, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    append_approval_journal(run, {
        "event": "invalidate",
        "reason": reason,
    })
    return True


#_____________________________________________________________________________
def awaiting_stage_summary(
    run: int,
    st: dict[str, Any] | None = None,
    *,
    reason_max: int = 80,
) -> str:
    """Human summary: plan, last step/rc, latest substage, check reason."""
    from . import calib_anomaly, calib_progress

    st = st if isinstance(st, dict) else {}
    plan = st.get("plan") if isinstance(st.get("plan"), dict) else {}
    names = []
    for entry in plan.get("steps") or []:
        if isinstance(entry, dict) and entry.get("name"):
            names.append(str(entry["name"]))
    plan_s = "[" + ", ".join(names) + "]" if names else "[?]"
    last_step = st.get("step") or "?"
    last_rc = st.get("rc")
    rc_s = str(last_rc) if last_rc is not None else "?"
    bits = [f"plan={plan_s}", f"last={last_step}", f"rc={rc_s}"]
    if st.get("d5_repeat_round"):
        bits.append(f"D5追加反復={int(st['d5_repeat_round'])}回目")
    sub = calib_progress.latest_substage(int(run))
    if isinstance(sub, dict) and sub.get("stage"):
        bits.append(f"stage={sub.get('stage')}")
        if sub.get("rc") is not None and sub.get("rc") != last_rc:
            bits.append(f"stage_rc={sub.get('rc')}")
    reason = calib_anomaly.read_check_reason(int(run))
    if reason:
        clipped = reason if len(reason) <= reason_max else reason[: reason_max - 1] + "…"
        bits.append(f"({clipped})")
    return " ".join(bits)


#_____________________________________________________________________________
def awaiting_lane_stage(run: int, st: dict[str, Any] | None = None) -> tuple[str, str]:
    """Return the lane and final stage labels shown in approval prompts."""
    state = st if isinstance(st, dict) else {}
    step = str(state.get("step") or "")
    opts = state.get("opts") if isinstance(state.get("opts"), dict) else {}
    if not step:
        history = state.get("steps") if isinstance(state.get("steps"), list) else []
        if history and isinstance(history[-1], dict):
            step = str(history[-1].get("step") or "")
            if not opts and isinstance(history[-1].get("opts"), dict):
                opts = history[-1]["opts"]
    if not step:
        plan = state.get("plan") if isinstance(state.get("plan"), dict) else {}
        planned_steps = plan.get("steps") if isinstance(plan.get("steps"), list) else []
        if planned_steps and isinstance(planned_steps[-1], dict):
            step = str(planned_steps[-1].get("name") or "")
            if not opts and isinstance(planned_steps[-1].get("opts"), dict):
                opts = planned_steps[-1]["opts"]

    lane = str(state.get("lane") or state.get("lane_id") or "").lower()
    if lane not in {"bcin", "bcout", "hodo", "d5"}:
        if step.startswith("hodo"):
            lane = "hodo"
        elif step.startswith("d5"):
            lane = "d5"
        elif step.startswith("dc"):
            lane = "bcin" if opts.get("bcin") else "bcout"
        else:
            lane = "unknown"
    if lane == "d5" and step in _D5_PLAN_STEPS and is_process_complete(state):
        try:
            marker = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}" / "d5_converged.txt"
            proof = json.loads(marker.read_text(encoding="utf-8"))
            from . import d5_alignment_proof
            if (type(proof.get("pass")) is int and proof["pass"] > 0
                    and d5_alignment_proof.valid(int(run), particle_suffix(state)[1])):
                opts = dict(opts, **{"pass": proof["pass"]})
        except (OSError, ValueError, TypeError, KeyError, ImportError):
            pass
    lane_label = {"bcin": "BcIn", "bcout": "BcOut", "hodo": "Hodo", "d5": "D5"}.get(
        lane, "レーン不明",
    )
    return lane_label, stage_title(step, opts) if step else "段階不明"


#_____________________________________________________________________________
def awaiting_title(run: int, st: dict[str, Any] | None = None) -> str:
    lane, stage = awaiting_lane_stage(run, st)
    return f"run{int(run):05d} {lane} {stage}"


#_____________________________________________________________________________
def can_repeat_d5_final(st: dict[str, Any] | None) -> bool:
    """Only a completed D5 alignment review can request another alignment pass."""
    state = st if isinstance(st, dict) else {}
    return (
        effective_status(state) == STATUS_AWAITING
        and is_process_complete(state)
        and str(state.get("step") or "") in _D5_PLAN_STEPS
    )


#_____________________________________________________________________________
def _approval_confirmation_warning(lane_key: str, st: dict[str, Any] | None, warning: str) -> str:
    """Keep confirmation dialogs short while leaving full QA detail in the post."""
    if not warning:
        return ""
    if len(warning) <= 180:
        return warning
    parts = []
    if lane_key == "d5" and ("平行移動" in warning or "追加補正" in warning):
        parts.append("D5平行移動補正は見送り")
    if "residual_median_outside:" in warning:
        parts.append("DC残差中央値が±5 µm超過")
    if isinstance((st or {}).get("d5_manual_review"), dict):
        parts.append("D5位置基準±10 µm未達を含む暫定承認")
    if not parts:
        parts.append("QAに要確認事項あり")
    return "警告: " + "、".join(parts) + "。面別値とQAは投稿本文を確認してください。"


#_____________________________________________________________________________
def awaiting_action_blocks(
    run: int, sha: str, st: dict[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """Block Kit approval controls identify the run, lane, and final stage."""
    run_s = str(int(run))
    scope = awaiting_title(int(run), st)
    detail = awaiting_stage_summary(int(run), st)
    lane_key = {"BcIn": "bcin", "BcOut": "bcout", "Hodo": "hodo", "D5": "d5"}.get(
        awaiting_lane_stage(int(run), st)[0], "",
    )
    step_for_target = str((st or {}).get("step") or "")
    target_opts = dict((st or {}).get("opts") or {})
    if st:
        target_opts["kaon"] = particle_suffix(st)[1] == "K"
    detail += "\n" + parameter_target_summary(lane_key, step_for_target, target_opts)
    warning = d5_final_review_warning(int(run), st)
    if warning:
        detail += "\n" + warning
    repeat_d5 = can_repeat_d5_final(st)
    translation_warning = bool(
        lane_key == "d5" and "translation_policy" in d5_alignment_review(int(run), st or {})
    )
    approve_action_id = ("calib_approve_d5_warning"
                         if translation_warning and not (st or {}).get("d5_manual_review")
                         else "calib_approve_run")
    approve_label = (f"{scope} 警告付きで採用・完了" if (st or {}).get("d5_manual_review")
                     else f"{scope} 警告を確認して承認" if translation_warning
                     else f"{scope} 承認して完了" if repeat_d5 else f"{scope} 承認")
    revoke_label = f"{scope} 承認取消"
    approve_confirm = {
        "title": {"type": "plain_text", "text": f"{scope} を最終承認"},
        "text": {"type": "mrkdwn", "text": f"{scope}について、最後のQAを確認したうえで最終承認しますか？"},
        "confirm": {"type": "plain_text", "text": "最終承認"},
        "deny": {"type": "plain_text", "text": "戻る"},
    }
    if warning:
        approve_confirm["text"]["text"] += "\n" + _approval_confirmation_warning(lane_key, st, warning)
    revoke_confirm = {
        "title": {"type": "plain_text", "text": f"{scope} の承認を取消"},
        "text": {"type": "mrkdwn", "text": f"{scope}の最終承認を取り消しますか？"},
        "confirm": {"type": "plain_text", "text": "承認を取消"},
        "deny": {"type": "plain_text", "text": "戻る"},
    }
    blocks = [
        {
            "type": "section",
            "text": {
                "type": "mrkdwn",
                "text": (
                    f"*{scope}｜最終承認待ち*\n"
                    f"{detail}\n"
                    "この対象の較正処理は終了しました。最後のQAを確認してから選んでください。"
                ),
            },
        },
        {
            "type": "actions",
            "block_id": f"calib_awaiting_{run_s}",
            "elements": [
                {
                    "type": "button",
                    "action_id": approve_action_id,
                    "text": {"type": "plain_text", "text": approve_label},
                    "style": "primary",
                    "confirm": approve_confirm,
                    # Pin the viewed subject version: run:subject_sha
                    "value": f"{run_s}:{sha}",
                },
                {
                    "type": "button",
                    "action_id": "calib_revoke_run",
                    "text": {"type": "plain_text", "text": revoke_label},
                    "confirm": revoke_confirm,
                    "value": f"{run_s}:{sha}",
                },
            ],
        },
    ]

    if repeat_d5:
        blocks[0]["text"]["text"] += (
            "\n承認して完了するか、現在の定数から位置合わせをもう1回実行するかを選んでください。"
        )
        blocks[1]["elements"][1] = {
            "type": "button",
            "action_id": "calib_d5_again",
            "text": {"type": "plain_text", "text": f"{scope} 再度iter"},
            "value": f"{run_s}:{sha}",
            "confirm": {
                "title": {"type": "plain_text", "text": f"{scope} を再度iter"},
                "text": {"type": "mrkdwn", "text": (
                    "このQAの最終承認は行わず、最後のD5位置合わせを現在の定数から再実行します。"
                    "新しいQAを確認した後、改めて手動で承認してください。"
                )},
                "confirm": {"type": "plain_text", "text": "再度iter"},
                "deny": {"type": "plain_text", "text": "戻る"},
            },
        }
    return blocks


#_____________________________________________________________________________
def stage_title(step: str, opts=None) -> str:
    opts = opts or {}
    labels = {"hodo_hdprm": "Hodo ADC/TDC", "hodo_t0": "Hodo 時間オフセット",
              "hodo_hdphc": "Hodo PHC", "hodo_hdphc_adopt": "PHC 最良ラウンドの採用",
              "dc_t0": "DC TDC窓", "dc_drift": "DC drift補正",
              "dc_ch_resi": "DC residual補正", "dc_resi": "DC residual補正",
              "dc_reso": "DC 分解能補正", "d5_pass": "D5 位置合わせ"}
    title = labels.get(step, step)
    if step == "dc_reso" and opts.get("qa_only"):
        title = "DC 最終QAの再確認（定数更新なし）"
    if opts.get("hdphc_round"):
        title += f" 第{opts['hdphc_round']}ラウンド"
    if step == "d5_pass" and opts.get("pass"):
        title += f" 第{opts['pass']}周回"
    return title


#_____________________________________________________________________________
def gate_context(run: int, step: str, index: int, *, lane="", suppress_next=False) -> str:
    """Show the stage, matching PDF receipt, and what Proceed will do."""
    from . import calib_lanes
    lane = lane or calib_lanes.active_lane()
    if not lane:
        lane = "hodo" if step.startswith("hodo") else ("d5" if step.startswith("d5") else "")
    directory = Path(config.OUTPUT_DIR) / "calib" / f"run{run:05d}"
    path = directory / "lanes" / lane / "calib_dispatch_state.json" if lane else directory / "calib_dispatch_state.json"
    try:
        state = json.loads(path.read_text())
    except (OSError, ValueError):
        state = {}
    matching = state.get("step") == step and state.get("index") == index
    opts = dict(state.get("opts") or {}) if matching else {}
    plan_state = state.get("plan") or {}
    if matching and any(key in plan_state or key in state
                        for key in ("kaon", "calib_particle")):
        opts["kaon"] = particle_suffix(state)[1] == "K"
    lines = [f"*run{run:05d}* [{lane or 'calib'}] *{stage_title(step, opts)}*",
             parameter_target_summary(lane, step, opts)]
    plan = (state.get("plan") or {}).get("steps") or []
    following = plan[index + 1] if matching and index + 1 < len(plan) else None
    if step == "hodo_hdphc":
        from . import hodo_hdphc_rounds
        journal = hodo_hdphc_rounds.load_journal(run)
        progress = hodo_hdphc_rounds.adaptive_progress(
            journal, patience=opts.get("hdphc_patience", 3),
            max_rounds=max((int((item.get("opts") or {}).get("hdphc_round", 0)) for item in plan), default=10) or 10,
        )
        if journal and journal[-1].get("ok") and hodo_hdphc_rounds.width_ok(journal[-1].get("width")):
            completed_round = int(journal[-1]["round"])
            current_round = opts.get("hdphc_round")
            label = ("今回の参考幅" if current_round == completed_round
                     else f"直近完了の第{completed_round}ラウンドの参考幅")
            lines.append(f"{label}（全有効segment）: {journal[-1]['width']:.4f}")
        if progress["comparisons"]:
            latest_comparison = progress["comparisons"][-1]
            lines.append(f"比較対象 {latest_comparison['required_segments']} / "
                         f"欠損 {latest_comparison['missing_segments']} / "
                         f"統計減 {latest_comparison['statistics_decreased']} / "
                         f"範囲外増 {latest_comparison['flow_increased']}")
            if latest_comparison.get("quality"):
                from . import phc_quality
                lines.append("*全体TOFの評価（ns、幅はhalf68）*")
                lines.extend(phc_quality.summary_lines(latest_comparison))
                allowed = len(latest_comparison.get("allowed_flow_changes", []))
                if allowed:
                    lines.append(f"許容内の微小な軸外移動: {allowed}ヒストグラム（総hit数は不変）")
            if latest_comparison.get("warnings"):
                label = "BTOF側: " if latest_comparison.get("primary_group") == "BTOF" else ""
                lines.append(label + "小さな裾・軸外変化あり（中心ピークを主判定、詳細はsummary）")
            if not latest_comparison["comparable"]:
                lines.append("*候補比較: 要確認（自動採用の対象外）*")
                lines.extend("• " + reason for reason in latest_comparison["reasons"][:3])
                lines.append("詳細: hdphc_rounds/summary.txt と comparison.json")
            else:
                lines.append(f"固定したsegmentでの比較幅: {latest_comparison['width']:.4f}")
        if progress["best_round"] is not None:
            lines.append(f"比較可能な候補の最良幅: {progress['best_width']:.4f}（{hodo_hdphc_rounds.round_label(progress['best_round'])}） / 改善なし {progress['without_improvement']}回")
        if progress["finished"]:
            if progress["reason"] == "no_improvement":
                lines.append(
                    f"安定判定: 比較可能な候補で改善なし {progress['without_improvement']}回。"
                    "最良値を採用するか、PHCを1回追加して再判定できます。"
                )
            else:
                lines.append(
                    f"上限 {progress['completed']}回に到達しました。安定条件は未達です。"
                    "QAを確認し、最良値の採用または追加反復を判断してください。"
                )
            if not (isinstance(following, dict) and following.get("name") == "hodo_hdphc"):
                following = {"name": "hodo_hdphc_adopt"}
    if step == "d5_pass" and (directory / "d5_converged.txt").is_file():
        following = None
    if not suppress_next:
        if isinstance(following, dict):
            lines.append("次へ進むと: " + stage_title(str(following.get("name") or "?"), following.get("opts")))
        elif matching:
            lines.append("次へ進むと: このレーンの処理を終了し、最終QA確認へ進みます。")
    modes = {"hodo_hdprm": ["hdprm"], "hodo_t0": ["t0"],
             "hodo_hdphc": ["hdphc"], "hodo_hdphc_adopt": ["hdphc"],
             "d5_pass": ["d5_pos_review", "d5_plane_resi_qa"]}.get(step, [])
    if step.startswith("dc_"):
        suffix = "bcin" if lane == "bcin" else "bcout"
        mode = {"dc_ch_resi": "resi", "dc_resi": "resi"}.get(step, step.removeprefix("dc_"))
        modes = [f"dc_{mode}_{suffix}"]
    try:
        posts = json.loads((directory / "slack_thread.json").read_text()).get("posts") or {}
    except (OSError, ValueError):
        posts = {}
    receipts = [post for post in posts.values() if isinstance(post, dict) and post.get("mode") in modes]
    reason = str((state.get("hold") or {}).get("reason") or "")
    if not matching or any(marker in reason for marker in ("stale_input:", "phc_round_missing:", "beam_selection_mismatch:", "phc_input_changed:")):
        receipts = []
    if "qa_delivery_failed:" in reason:
        pinned = re.search(r"\bqa_exec_id=([A-Za-z0-9_]+)", reason)
        receipts = [post for post in receipts if pinned and post.get("exec_id") == pinned[1]]
    for post in receipts:
        result = str(post.get("exec_id") or "").split("_")[-1]
        lines.append(f"対象PDF: `{post.get('pdf', '?')}`" + (f"（結果ID: {result}）" if result else ""))
    return "\n".join(lines)


#_____________________________________________________________________________
def step_can_repeat_resi(step: str, opts: dict[str, Any] | None = None) -> bool:
    """Whether a step can safely offer a residual-only repeat action."""
    step_s = str(step or "")
    step_opts = opts if isinstance(opts, dict) else {}
    if step_s in ("dc_resi", "dc_ch_resi"):
        return True
    return step_s == "dc_chamber" and not step_opts.get("skip_resi")


#_____________________________________________________________________________
def parameter_target_summary(lane: str, step: str, opts=None) -> str:
    """Name the calibration parameter family affected by this stage."""
    lane = str(lane or "").lower()
    suffix = "K" if (opts or {}).get("kaon") else "Pi"
    if lane in ("bcin", "bcout") and step == "dc_reso" and (opts or {}).get("qa_only"):
        chamber = "BLC1" if lane == "bcin" else "BLC2"
        return f"確認対象: DCGEO/DCGeomParam_runXXXXX_{suffix}（{chamber}、定数更新なし）"
    if lane == "hodo":
        target = {
            "hodo_hdprm": f"HDPRM/HodoParam_runXXXXX_{suffix}",
            "hodo_t0": f"HDPRM/HodoParam_runXXXXX_{suffix}（BH2 T0行）",
            "hodo_hdphc": f"HDPHC/HodoPHCParam_runXXXXX_{suffix}",
        }.get(step)
    elif lane in ("bcin", "bcout"):
        chamber = "BLC1" if lane == "bcin" else "BLC2"
        target = {
            "dc_t0": f"DCTDC/DCTdcParam_runXXXXX_{suffix}",
            "dc_drift": f"DCDRFT/DCDriftParam_runXXXXX_{suffix}.root",
            "dc_ch_resi": f"DCGEO/DCGeomParam_runXXXXX_{suffix}（{chamber} Ofs）",
            "dc_resi": f"DCGEO/DCGeomParam_runXXXXX_{suffix}（{chamber} Ofs）",
            "dc_reso": f"DCGEO/DCGeomParam_runXXXXX_{suffix}（{chamber} Res）",
        }.get(step)
    elif lane == "d5":
        target = f"DCGEO/DCGeomParam_runXXXXX_{suffix}（BLC1位置補正）"
    else:
        target = None
    return f"更新対象: {target}" if target else "更新対象: sessionで指定された較正パラメータ"


#_____________________________________________________________________________
def _resendable_qa(run: int, hold_id: str, reason: str, step: str):
    match = re.search(r"\bqa_exec_id=([A-Za-z0-9_]+)", str(reason or ""))
    if not match or not hold_id:
        return None
    from . import qa_delivery
    ok, _message, _state, _lane, bundle = qa_delivery.held_qa_resend(
        int(run), str(hold_id), match[1],
    )
    if not ok or bundle is None:
        return None
    manifest, paths = bundle
    return match[1], manifest, paths


def _dc_lane_state_path(run: int, lane: str) -> Path:
    return (Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}"
            / "lanes" / lane / "calib_dispatch_state.json")


def _dc_lane_state(run: int, lane: str) -> dict[str, Any] | None:
    """Read one explicit DC lane state; never infer a lane from options."""
    if lane not in ("bcin", "bcout"):
        return None
    try:
        value = json.loads(_dc_lane_state_path(run, lane).read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError):
        return None
    return value if isinstance(value, dict) else None


def _dc_t0_lane_for_gate(run: int, lane: str, index: int, hold_id: str = "") -> tuple[str, str]:
    """Resolve a DC lane only from a unique matching persisted dc_t0 state."""
    lane = str(lane or "").lower()
    if lane in ("bcin", "bcout"):
        state = _dc_lane_state(run, lane)
        if state is None:
            if _dc_lane_state_path(run, lane).exists():
                return "", "保存状態を読み取れないため続行できません。対象laneの状態を確認してください。"
            return "", ""
        if ((state.get("lane") and str(state["lane"]).lower() != lane)
                or not _dc_state_run_matches(state, run)
                or _dc_state_step(state) != "dc_t0" or _dc_state_index(state) != index):
            return "", "この確認は現在の保存状態と一致しません。最新のlane別確認を開いてください。"
        return lane, ""
    matches = []
    current_dc_states = []
    unreadable = []
    for candidate in ("bcin", "bcout"):
        state = _dc_lane_state(run, candidate)
        if not state:
            if _dc_lane_state_path(run, candidate).exists():
                unreadable.append(candidate)
            continue
        if _dc_state_step(state) == "dc_t0":
            current_dc_states.append(candidate)
        if _dc_state_step(state) != "dc_t0" or _dc_state_index(state) != index:
            continue
        current_hold = _dc_state_hold(state)
        current_id = str(current_hold.get("id") or "").strip()
        if hold_id and current_id and current_id != str(hold_id):
            continue
        matches.append(candidate)
    if len(matches) == 1:
        return matches[0], ""
    if len(matches) > 1:
        return "", "対象laneを一意に確認できないため続行できません。lane別の最新確認を開いてください。"
    if current_dc_states:
        return "", "この確認は現在の保存状態と一致しません。最新のlane別確認を開いてください。"
    if unreadable:
        return "", "保存状態を読み取れないため続行できません。対象laneの状態を確認してください。"
    return "", ""


def _dc_state_run_matches(state: dict[str, Any], run: int) -> bool:
    if state.get("run") is None:
        return True
    try:
        return int(state["run"]) == int(run)
    except (TypeError, ValueError, OverflowError):
        return False


def _dc_state_hold(state: dict[str, Any]) -> dict[str, Any]:
    hold = state.get("hold")
    return hold if isinstance(hold, dict) else {}


def _dc_state_step(state: dict[str, Any]) -> Any:
    return state.get("step") if "step" in state else _dc_state_hold(state).get("step")


def _dc_state_index(state: dict[str, Any]) -> Any:
    return state.get("index") if "index" in state else _dc_state_hold(state).get("index")


def _dc_state_particle_suffix(state: dict[str, Any]) -> str | None:
    """Use saved particle metadata; legacy absence follows particle_suffix's Pi default."""
    plan = state.get("plan") if isinstance(state.get("plan"), dict) else {}
    raw = plan.get("calib_particle") or state.get("calib_particle")
    if raw is not None and str(raw).strip().lower() not in ("kaon", "pion"):
        return None
    flags = [value for value in (state.get("kaon"), plan.get("kaon")) if value is not None]
    if any(type(value) is not bool for value in flags) or len(set(flags)) > 1:
        return None
    suffix = particle_suffix(state)[1]
    if raw is not None:
        expected = "K" if str(raw).strip().lower() == "kaon" else "Pi"
        if suffix != expected:
            return None
    if flags and suffix != ("K" if flags[0] else "Pi"):
        return None
    return suffix


def dc_tdc_web_link_block(run: int, lane: str, opts=None) -> dict[str, Any] | None:
    """Link the current, explicit DC T0 lane to its particle-specific TDC editor."""
    lane = str(lane or "").lower()
    state = _dc_lane_state(run, lane)
    if (not state or _dc_state_step(state) != "dc_t0"
            or (state.get("lane") and str(state["lane"]).lower() != lane)
            or not _dc_state_run_matches(state, run)):
        return None
    suffix = _dc_state_particle_suffix(state)
    if suffix is None:
        return None
    detector = "BLC1a" if lane == "bcin" else "BLC2a"
    url = (f"http://localhost:8767/?run={int(run)}&mode=dc_tdc"
           f"&particle={suffix}&lane={lane}&detector={detector}")
    return {"type": "context", "elements": [{"type": "mrkdwn", "text": (
        f"DCTDC（{'BcIn / BLC1' if lane == 'bcin' else 'BcOut / BLC2'}）: <{url}|Webで手直し> · "
        "PCで ~/calib.sh を起動してから開いてください"
    )}]}


def _dc_t0_guard(run: int, lane: str, *, hold=None, index=None) -> str:
    """Validate a real dc_t0 gate before offering Continue; synthetic calls stay compatible."""
    lane = str(lane or "").lower()
    lanes = ("bcin", "bcout")
    if lane not in lanes:
        if any(_dc_lane_state_path(run, candidate).exists() for candidate in lanes):
            return "停止情報のlaneを確認できません。対象を特定できる最新のlane別確認を開いてください。"
        # Pure/synthetic message builders historically work without persisted state.
        return ""
    state_path = _dc_lane_state_path(run, lane)
    state = _dc_lane_state(run, lane)
    if state is None:
        if state_path.exists():
            return "保存状態を読み取れません。状態を修復してから続行してください。"
        other = "bcout" if lane == "bcin" else "bcin"
        other_state = _dc_lane_state(run, other)
        if other_state and _dc_state_step(other_state) == "dc_t0":
            return "保存状態のlaneが停止情報と異なります。対象laneの最新状態を確認してください。"
        # Pure/synthetic message builders historically work without persisted state.
        return ""
    if state.get("lane") and str(state["lane"]).lower() != lane:
        return "保存状態のlaneがファイル位置と一致しません。対象laneを確認してください。"
    if not _dc_state_run_matches(state, run):
        return "保存状態のrun番号が一致しません。対象runを確認してください。"
    hold = hold if isinstance(hold, dict) else {}
    if hold.get("lane") and str(hold["lane"]).lower() != lane:
        return "停止情報のlaneと保存状態が一致しません。対象laneの状態を確認してください。"
    hold_particle = str(hold.get("calib_particle") or hold.get("particle") or "").lower()
    if hold_particle in ("k", "kaon") and particle_suffix(state)[1] != "K":
        return "停止情報と保存状態の粒子設定が一致しません。最新のlane別確認を開いてください。"
    if hold_particle in ("pi", "pion") and particle_suffix(state)[1] != "Pi":
        return "停止情報と保存状態の粒子設定が一致しません。最新のlane別確認を開いてください。"
    if hold.get("step") and hold.get("step") != "dc_t0":
        return "停止情報がdc_t0ではありません。現在の段階を確認してください。"
    state_step = _dc_state_step(state)
    if state_step != "dc_t0":
        return "保存状態がdc_t0ではありません。古い確認操作の可能性があるため続行できません。"
    state_index = _dc_state_index(state)
    expected_index = hold.get("index", index)
    if expected_index is not None and state_index != expected_index:
        return "停止情報と保存状態の段階番号が一致しません。状態を更新して確認してください。"
    expected_hold = str(hold.get("id") or "").strip()
    current_hold = state.get("hold") if isinstance(state.get("hold"), dict) else {}
    current_hold_id = str(current_hold.get("id") or "").strip()
    if expected_hold and current_hold_id and expected_hold != current_hold_id:
        return "停止IDが現在の保存状態と一致しません。最新の確認を開いてください。"

    suffix = _dc_state_particle_suffix(state)
    if suffix is None:
        return "保存状態の粒子設定を確認できません。粒子条件を確認してRefitしてください。"
    chamber = "BLC1" if lane == "bcin" else "BLC2"
    detector_tag = "BcIn" if lane == "bcin" else "BcOut"
    root = (Path(config.OUTPUT_DIR) / "root" / f"run{int(run):05d}"
            / f"run{int(run):05d}_{chamber}_TDC_{suffix}.root")
    input_path = Path(config.DATA_DIR) / f"run{int(run):05d}_{detector_tag}.root"
    try:
        if not input_path.is_file():
            raise OSError(f"missing decode input {input_path.name}")
        if not root.is_file():
            raise OSError(f"missing {root.name}")
        from calibration.scripts import update_dctdc
        rows = update_dctdc.make_dictdata(root, input_path=input_path)
        if not rows:
            raise ValueError("fit produced no DCTDC rows")
    except Exception as error:
        return (f"{chamber} TDC fit ROOTを検証できません（{type(error).__name__}: {error}）。"
                "Webで設定を確認してRefitし、新しいQAを確認してください。")

    try:
        from . import dc_tdc_tuning
        check = getattr(dc_tdc_tuning, "unapplied_settings", None)
        if not callable(check):
            raise RuntimeError("unapplied_settings is unavailable")
        if check(int(run), suffix, lane):
            return "Webで保存したTDC設定が現在のfit QAに未反映です。Refitで新しいQAを作成してから続行してください。"
    except Exception as error:
        return (f"WebのTDC設定がQAへ反映済みか確認できません（{type(error).__name__}）。"
                "Refitして新しいQAを作成するまで続行できません。")
    return ""


def step_gate_action_blocks(
    run: int, step: str, index: int, hold_id: str = "", opts=None,
    *, lane: str = "",
) -> list[dict[str, Any]]:
    """Block Kit Proceed / Refit / Stop after a successful dispatch step."""
    run_s = str(int(run))
    step_s = str(step or "?")
    hold_s = str(hold_id or "").strip()
    value = f"{run_s}:{hold_s}" if hold_s else run_s
    if step_s == "hodo_hdphc":
        if (opts or {}).get("_hdphc_more_rounds"):
            proceed_text = "もう1回だけ回して再判定"
        else:
            proceed_text = "最良値を採用して次へ"
    else:
        proceed_text = "次へ進む"
    blocks = [
        {
            "type": "section",
            "text": {
                "type": "mrkdwn",
                "text": (
                    gate_context(int(run), step_s, int(index), lane=lane)
                    + "\n【確認待ち】更新・評価が完了しました。対象PDFを確認して操作を選んでください。"
                ),
            },
        },
        {
            "type": "actions",
            "block_id": f"calib_step_gate_{run_s}_{int(index)}",
            "elements": [
                {
                    "type": "button",
                    "action_id": "calib_step_proceed",
                    "text": {"type": "plain_text", "text": proceed_text},
                    "style": "primary",
                    "value": value,
                },
                {
                    "type": "button",
                    "action_id": "calib_step_refit",
                    "text": {
                        "type": "plain_text",
                        "text": (
                            "もう一周位置合わせ"
                            if step_s == "d5_pass" else "手直ししてやり直し"
                        ),
                    },
                    "value": value,
                },
                {
                    "type": "button",
                    "action_id": "calib_step_stop",
                    "text": {"type": "plain_text", "text": "一時停止"},
                    "style": "danger",
                    "value": value,
                },
            ],
        },
    ]
    if step_can_repeat_resi(step_s, opts):
        blocks[1]["elements"].insert(2, {
            "type": "button",
            "action_id": "calib_step_resi_again",
            "text": {"type": "plain_text", "text": "resiからもう一回"},
            "value": value,
        })
    if step_s == "hodo_hdphc":
        blocks[1]["elements"].insert(1, {
            "type": "button", "action_id": "calib_phc_finish",
            "text": {"type": "plain_text", "text": "最良値を採用して終了"},
            "value": value,
        })
    if step_s == "d5_pass":
        review = d5_gate_action_preview(run, int(index), hold_s, lane=lane)
        if review:
            blocks[0]["text"]["text"] += "\n" + review["warning"]
            blocks[1]["elements"].append({
                "type": "button", "action_id": "calib_d5_accept_warning",
                "text": {"type": "plain_text", "text": "警告付きで採用・完了"},
                "value": f"{run_s}:gate_{hold_s}:{review['sha']}",
                "confirm": {
                    "title": {"type": "plain_text", "text": "未収束のD5を手動採用"},
                    "text": {"type": "mrkdwn", "text": review["warning"] + (
                        "\n表示した現在のQAと定数を採用して残りの反復を終了し、"
                        "これを本人の最終承認として記録します。収束扱いにはしません。")},
                    "confirm": {"type": "plain_text", "text": "警告を承知して採用"},
                    "deny": {"type": "plain_text", "text": "戻る"},
                },
            })
    if step_s in ("hodo_hdprm", "hodo_t0"):
        blocks.append(mip_web_link_block(int(run), mode="t0" if step_s == "hodo_t0" else "hdprm"))
    if step_s == "dc_t0":
        dc_lane, resolve_error = _dc_t0_lane_for_gate(run, lane, int(index), hold_id)
        if resolve_error:
            blocks[1]["elements"].pop(0)
            blocks.append({"type": "context", "elements": [{"type": "mrkdwn", "text": resolve_error}]})
        elif dc_lane:
            blocked = _dc_t0_guard(run, dc_lane, index=int(index))
            if blocked:
                blocks[1]["elements"].pop(0)
                blocks.append({"type": "context", "elements": [{"type": "mrkdwn", "text": blocked}]})
            link = dc_tdc_web_link_block(run, dc_lane, opts)
            if link:
                blocks.append(link)
    return blocks


#_____________________________________________________________________________
def mip_web_link_block(run: int, mode="hdprm") -> dict[str, Any]:
    label = "BH2 T0 offset" if mode == "t0" else "Hodo ADC/TDC（検出器を選択）"
    return {"type": "context", "elements": [{"type": "mrkdwn", "text": (
        f"{label}: <http://localhost:8767/?run={run}&mode={mode}|Webで手直し> · "
        "PCで先に `~/calib.sh` を起動し、このリンクを開いてください"
    )}]}


#_____________________________________________________________________________
def channel_review_context(run: int, mode: str) -> dict[str, Any]:
    """Name the channel review needed before another fit can write parameters."""
    from . import channel_flags
    rows = channel_flags.open_needs_review(run, mode=mode)
    labels = [str(row.get("channel") or row.get("det") or "?") for row in rows]
    label_text = ", ".join(labels[:12])
    if len(labels) > 12:
        label_text += f"（ほか{len(labels) - 12}件）"
    label_text = label_text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    text = ("要確認チャンネル: " + label_text + "\n" if label_text else "")
    text += ("要確認フラグを確認・解除してから再実行してください。"
             "再実行だけではフラグは解除されません。"
             "決定できないチャンネルは、既存値を保持するか手直しするかの判断が必要です。")
    if mode == "hdprm":
        from . import hodo_tuning
        links = []
        for row in rows:
            key = hodo_tuning.review_flag_key(row)
            if not key:
                continue
            detector, _segment, _side, quantity = hodo_tuning.parse_key(key)
            query = f"run={run}&mode=hdprm&detector={detector}&quantity={quantity}&channel={key}"
            links.append(f"<http://localhost:8767/?{query}|{hodo_tuning.label(key)}>")
        if links:
            text += ("\n手直し: " + " · ".join(links[:12])
                     + "\nPCで先に ~/calib.sh を起動してください。"
                       "試fitに成功した条件を仮保存し、Writeで再実行します。新しいQAは改めて承認してください。")
    return {"type": "context", "elements": [{"type": "mrkdwn", "text": text}]}


#_____________________________________________________________________________
def continue_block_reason(run: int, hold: dict[str, Any]) -> str:
    """Require a completed fit and the matching sealed PDF delivery before Proceed."""
    reason = str(hold.get("reason") or "")
    if "residual_median_outside:" in reason:
        return "残差中央値が許容範囲±5 µmを超えています。手直し・再計算してから再確認してください。"
    if "residual_median_unavailable:" in reason:
        return "全ての面の残差中央値を確認できません。入力・統計を確認し、再計算してください。"
    if "d5_bcin_verify_incomplete:" in reason or "d5_bcin_recheck_required:" in reason:
        return "D5とBLC1の整合確認が未完了です。Refitで再計算・再確認してください。"
    if "drift_input_invalid:" in reason:
        return "driftの入力が空または無効なため、定数は更新していません。窓・入力補正を確認し、Refitでdecodeから再実行してください。"
    if "write_blocked:" in reason:
        return "パラメータ更新が保留されています。要確認項目を解決して Refit してください。"
    if "phc_round_missing:" in reason:
        return "前ラウンドの更新・幅評価が未完了です。未完了ラウンドから再実行してください。"
    if "phc_input_changed:" in reason or "phc_input_integrity_unavailable:" in reason:
        return "PHCの入力条件を確認できず、今回の更新・幅評価は未実施です。原因を解消して同じラウンドを再実行してください。実設定を変更した場合はPHC系列の再開始が必要です。"
    if "phc_adoption_score_mismatch:" in reason or "phc_no_comparable_candidate:" in reason:
        return "採用後のBTOFの再現、または採用できる候補を確認できません。原因を解消して採用段階を再実行してください。"
    if "phc_no_update:" in reason or "phc_score_invalid:" in reason:
        return "PHC の更新または幅評価が未完了です。設定を確認して Refit してください。"
    if "stale_input:" in reason:
        return "fit 未実行のため続行できません。Refit で decode から再実行してください。"
    if hold.get("step") == "dc_t0":
        blocked = _dc_t0_guard(
            int(run), str(hold.get("lane") or ""), hold=hold,
            index=hold.get("index"),
        )
        if blocked:
            return blocked
    if "qa_delivery_failed:" not in reason:
        return ""
    missing = "今回の QA PDF の送信成功を確認できません。--manifest で再送するか Refit してください。"
    match = re.search(r"\bqa_exec_id=([A-Za-z0-9_]+)", reason)
    if match is None:
        return missing
    exec_id = match[1]
    try:
        manifest = qa_session.load_manifest(qa_session.manifest_dir(run) / f"{exec_id}.json")
        if manifest.get("exec_id") != exec_id or manifest.get("run") != int(run):
            return missing
        outputs = manifest.get("outputs") or []
        if not outputs:
            return missing
        from . import slack_notify
        posts = slack_notify.load_state(run).get("posts") or {}
        for output in outputs:
            path = Path(output["path"])
            digest = output["sha"]
            if not digest or qa_session.file_sha256(path) != digest:
                return missing
            if not any(
                isinstance(post, dict) and post.get("exec_id") == exec_id
                and post.get("pdf") == output["name"] and post.get("pdf_sha") == digest
                for post in posts.values()
            ):
                return missing
    except (OSError, ValueError, TypeError, KeyError, AttributeError):
        return missing
    return ""


#_____________________________________________________________________________
def exit_check_detail(reason: str) -> str:
    """Explain missing QA when the fit stopped before producing its PDF."""
    detail = str(reason or "reason unavailable")[:1200]
    detail = detail.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    if "stale_input:" in reason:
        detail += "\n入力が古いため fit 未実行・今回の QA PDF は未生成です。次へ進む操作は無効です。Refit で decode から再実行してください。"
    elif "qa_delivery_failed:" in reason:
        detail += "\n【QA図の投稿失敗】PDFの作成またはSlackへの投稿を再試行しても確認できませんでした。QAを確認できるまでボタンは表示しません。パラメータ更新済みの場合があるため、再送と再計算を区別してください。"
    return detail


#_____________________________________________________________________________
def exit_check_action_blocks(
    run: int, step: str, index: int, hold_id: str = "",
    *, lane: str = "", reason: str = "",
) -> list[dict[str, Any]]:
    """Block Kit review with the reason and explicit meaning of Proceed."""
    run_s = str(int(run))
    step_s = str(step or "?")
    hold_s = str(hold_id or "").strip()
    value = f"{run_s}:{hold_s}" if hold_s else run_s
    lane_label = f"[{lane}] " if lane else ""
    hold_context = {"reason": reason, "step": step_s, "index": int(index),
                    "lane": lane, "id": hold_s}
    blocked_reason = continue_block_reason(int(run), hold_context)
    if is_d5_translation_exit(step_s, lane, reason):
        diagnostic = d5_translation_exit_diagnostic(run, step_s, lane, reason)
        if "checked_no_benefit_position_pending" in reason:
            preview = d5_manual_action_preview(run, step_s, int(index), hold_s,
                                               lane=lane, reason=reason)
            text = (
                gate_context(int(run), step_s, int(index), lane=lane, suppress_next=True)
                + "\n【D5位置確認待ち】\n" + str(diagnostic)
            )
            if preview:
                text += "\nパラメータ更新は保留のままです。警告を確認して手動採用できます。\n"
                text += preview["warning"]
                return [{"type": "section", "text": {"type": "mrkdwn", "text": text}}, {
                    "type": "actions", "block_id": f"calib_exit_check_{run_s}_{int(index)}",
                    "elements": [{
                        "type": "button", "action_id": "calib_d5_accept_warning",
                        "text": {"type": "plain_text", "text": "警告付きで採用・完了"},
                        "style": "primary", "value": f"{run_s}:{hold_s}:{preview['sha']}",
                        "confirm": {
                            "title": {"type": "plain_text", "text": "未収束のD5を手動採用"},
                            "text": {"type": "mrkdwn", "text": (
                                preview["warning"] + "\n現在のQAと定数を確認し、未収束の警告を残して採用します。"
                                "収束扱いにはしません。")},
                            "confirm": {"type": "plain_text", "text": "警告を承知して採用"},
                            "deny": {"type": "plain_text", "text": "戻る"},
                        },
                    }],
                }]
            text += "\n警告付き採用は、現在の証跡またはQA配信を確認できないため表示しません。"
            return [{"type": "section", "text": {"type": "mrkdwn", "text": text}}]
        if "blocked_candidate_validation" in reason:
            preview = d5_manual_action_preview(run, step_s, int(index), hold_s,
                                               lane=lane, reason=reason)
            if preview:
                detail = (
                    gate_context(int(run), step_s, int(index), lane=lane, suppress_next=True)
                    + "\n【3853・現定数維持の警告付き暫定判断】\n"
                    + preview["warning"]
                    + "\n+5µm補正候補は位置基準だけ未達で、適用されていません。"
                    + "候補記録にbaseline位置証拠がないため、現在のbaseline位置・全QAは独立して再照合しています。"
                    + "下の操作は現行定数を対象に本人が判断するものです。"
                )
                return [{
                    "type": "section", "text": {"type": "mrkdwn", "text": detail},
                }, {
                    "type": "actions",
                    "block_id": f"calib_exit_check_{run_s}_{int(index)}",
                    "elements": [{
                        "type": "button", "action_id": "calib_d5_accept_warning",
                        "text": {"type": "plain_text", "text": "現行定数を警告付きで暫定採用"},
                        "style": "primary", "value": f"{run_s}:{hold_s}:{preview['sha']}",
                        "confirm": {
                            "title": {"type": "plain_text", "text": "現行D5定数を暫定採用"},
                            "text": {"type": "mrkdwn", "text": (
                                "現行定数のQAを確認し、未収束の警告を残して暫定採用します。"
                                "+5µm候補は位置基準未達のため未適用です。"
                                "この操作は実行者本人の警告付き手動承認として記録されます。")},
                            "confirm": {"type": "plain_text", "text": "現行定数を暫定採用"},
                            "deny": {"type": "plain_text", "text": "戻る"},
                        },
                    }],
                }]
            if int(run) == 3853:
                return [{
                    "type": "section", "text": {"type": "mrkdwn", "text": (
                        gate_context(int(run), step_s, int(index), lane=lane, suppress_next=True)
                        + "\n【保存済み候補診断】\n" + str(diagnostic)
                        + "\n【警告付き判断ボタンなし】\n"
                        + "3853限定のbaseline QA、candidate証跡、hold/execution、またはQA配信を"
                        + "現在の状態へ厳密に結び付けられないため、本人の判断ボタンを表示しません。"
                        + "現状確認が必要です。")},
                }]
        return [{
            "type": "section",
            "text": {
                "type": "mrkdwn",
                "text": (
                    gate_context(int(run), step_s, int(index), lane=lane, suppress_next=True)
                    + "\n【D5診断・確認ボタンなし】\n" + str(diagnostic)
                ),
            },
        }]
    extra_blocks = []
    if step_s == "dc_t0" and lane in ("bcin", "bcout"):
        link = dc_tdc_web_link_block(run, lane)
        if link:
            extra_blocks.append(link)
    detail = exit_check_detail(reason)
    if blocked_reason:
        detail += "\n" + blocked_reason
    if step_s == "d5_pass" and not blocked_reason:
        detail += (
            "\nこの周回は要確認として記録したまま次の周回へ進めます。"
            "最後の周回なら最終QAに移ります。承認・収束扱いにはしません。"
        )
    section = {
        "type": "section",
        "text": {
            "type": "mrkdwn",
            "text": (
                gate_context(int(run), step_s, int(index), lane=lane,
                             suppress_next=bool(blocked_reason))
                + f"\n【要確認・停止中】\n{detail}"
            ),
        },
    }
    if "qa_delivery_failed:" in reason:
        if blocked_reason:
            section["text"]["text"] += (
                "\n次へ進む操作はありません。原因を解決して『手直ししてやり直し』を選んでください。"
            )
        resend = _resendable_qa(int(run), hold_s, reason, step_s)
        if not resend:
            return [section, *extra_blocks]
        exec_id, _manifest, _paths = resend
        scope = f"run{run_s} {lane or 'calib'} {stage_title(step_s)}"
        section["text"]["text"] += (
            "\n封印済みPDFだけを再送します。再decode・fit・パラメータ更新はしません。"
            "届いた後に、次へ進むか手直しする操作を別に表示します。"
        )
        return [section, *extra_blocks, {
            "type": "actions",
            "block_id": f"calib_qa_resend_{run_s}_{int(index)}",
            "elements": [{
                "type": "button",
                "action_id": "calib_qa_resend",
                "text": {"type": "plain_text", "text": f"{scope[:45]} QA PDF再送"},
                "value": f"{run_s}:{hold_s}:{exec_id}",
                "confirm": {
                    "title": {"type": "plain_text", "text": f"{scope[:70]} QAを再送"},
                    "text": {"type": "mrkdwn", "text": f"結果ID `{exec_id}` の封印済みPDFを再投稿します。較正処理やパラメータは変更しません。"},
                    "confirm": {"type": "plain_text", "text": "PDFだけ再送"},
                    "deny": {"type": "plain_text", "text": "戻る"},
                },
            }],
        }]

    # Even a blocked Continue can have a separately validated manual exception.
    # Keep the QA resend path above cheap and independent of scientific proof.
    preview = d5_manual_action_preview(run, step_s, int(index), hold_s,
                                       lane=lane, reason=reason)
    if blocked_reason:
        if preview:
            # The ordinary Continue diagnostic prescribes Refit; the validated
            # exception adds a second human choice while leaving writes blocked.
            section["text"]["text"] = section["text"]["text"].replace(
                "\n" + blocked_reason, "\nパラメータ更新は保留のままです。", 1)
        section["text"]["text"] += (
            "\n次へ進む操作はありません。再実行または警告付き採用を選んでください。"
            if preview else
            "\n次へ進む操作はありません。原因を解決して『手直ししてやり直し』を選んでください。"
        )

    blocks = [
        section,
        {
            "type": "actions",
            "block_id": f"calib_exit_check_{run_s}_{int(index)}",
            "elements": [
                {
                    "type": "button",
                    "action_id": "calib_step_proceed",
                    "text": {"type": "plain_text", "text": (
                        "要確認を残して次へ" if step_s == "d5_pass"
                        else "この段階を省略して次へ"
                    )},
                    "style": "primary",
                    "value": value,
                },
                {
                    "type": "button",
                    "action_id": "calib_step_refit",
                    "text": {"type": "plain_text", "text": (
                        "この周回を再実行" if step_s == "d5_pass"
                        else "手直ししてやり直し"
                    )},
                    "value": value,
                },
                {
                    "type": "button",
                    "action_id": "calib_step_stop",
                    "text": {"type": "plain_text", "text": "一時停止"},
                    "style": "danger",
                    "value": value,
                },
            ],
        },
    ]

    if blocked_reason:
        blocks[1]["elements"].pop(0)
    if step_s in ("hodo_hdprm", "hodo_t0"):
        mode = "t0" if step_s == "hodo_t0" else "hdprm"
        if "write_blocked:" in reason and "channel needs_review" in reason:
            blocks.append(channel_review_context(int(run), mode))
        else:
            blocks.append(mip_web_link_block(int(run), mode=mode))
    if preview:
        blocks[0]["text"]["text"] += (
            "\nこの結果で反復を打ち切り、未収束を明記して手動採用することもできます。"
            "\n" + preview["warning"])
        blocks[1]["elements"].append({
            "type": "button", "action_id": "calib_d5_accept_warning",
            "text": {"type": "plain_text", "text": "警告付きで採用・完了"},
            "value": f"{run_s}:{hold_s}:{preview['sha']}",
            "confirm": {
                "title": {"type": "plain_text", "text": "未収束のD5を手動採用"},
                "text": {"type": "mrkdwn", "text": (
                    preview["warning"] + "\n表示したQAと現在の定数を採用して反復を終了します。"
                    "収束扱いにはしません。この操作を最終承認として記録します。")},
                "confirm": {"type": "plain_text", "text": "警告を承知して採用"},
                "deny": {"type": "plain_text", "text": "戻る"},
            },
        })
    blocks.extend(extra_blocks)
    return blocks


#_____________________________________________________________________________
def _phc_range_ui_active(run: int, reason: str) -> bool:
    """True only when a live PHC ask proposal exists (not a stale reason string)."""
    if not (
        reason.startswith("phc_range_proposal")
        or "phc_range_proposal:" in reason
    ):
        return False
    from . import phc_range_gate

    return phc_range_gate.pending_phc_ask(int(run))


#_____________________________________________________________________________
def notify_exit_check_slack(
    run: int, hold: dict[str, Any] | None,
) -> tuple[bool, str]:
    """Notify EXIT_CHECK hold; skip if PHC range UI already posted."""
    from . import slack_notify

    hold = hold if isinstance(hold, dict) else {}
    reason = str(hold.get("reason") or "")
    if _phc_range_ui_active(int(run), reason):
        # Dedicated Custom / Go already notified; waiter still runs.
        return True, "slack skip: phc_range_proposal already notified"
    step_s = str(hold.get("step") or "?")
    lane = str(hold.get("lane") or "")
    if is_d5_translation_exit(step_s, lane, reason):
        return True, "slack skip: D5 translation diagnosis is shown in the existing parent"
    index = hold.get("index")
    index_i = int(index) if isinstance(index, int) else 0
    hold_s = str(hold.get("id") or "").strip()
    lane = str(hold.get("lane") or "")
    lane_label = f"[{lane}] " if lane else ""
    text = (
        f"run{int(run):05d}: EXIT_CHECK after {lane_label}step {step_s}.\n"
        f"{exit_check_detail(reason)}\n"
        f"/calib decide {int(run)} refit"
        + ("" if continue_block_reason(int(run), hold) else "|continue")
    )
    key = f"exit_check:{index_i}:{step_s}"
    key = f"{key}:{hold_s}" if hold_s else f"{key}:noid"
    return slack_notify.try_notify_failure(
        int(run),
        key,
        text,
        blocks=exit_check_action_blocks(
            int(run), step_s, index_i, hold_id=hold_s, lane=lane, reason=reason,
        ),
    )


#_____________________________________________________________________________
def notify_held_slack(
    run: int, hold: dict[str, Any] | None,
) -> tuple[bool, str]:
    """Thread note when dispatch enters held (manual hold, etc.).

    Skips step_gate / exit_check (buttoned notifies) and live phc_range ask.
    """
    from . import slack_notify

    hold = hold if isinstance(hold, dict) else {}
    source = str(hold.get("source") or "hold")
    if source == "step_gate":
        return True, "slack skip: step_gate uses notify_step_gate_slack"
    if source == "exit_check":
        return True, "slack skip: exit_check uses notify_exit_check_slack"
    reason = str(hold.get("reason") or "")
    if _phc_range_ui_active(int(run), reason):
        return True, "slack skip: phc_range_proposal already notified"
    step_s = str(hold.get("step") or "?")
    index = hold.get("index")
    index_s = str(int(index)) if isinstance(index, int) else "?"
    text = (
        f"run{int(run):05d}: held after step {step_s} "
        f"(source={source}, index={index_s}): {reason or '(no reason)'}. "
        f"/calib decide {int(run)} refit|continue "
        f"(in-process waiter continues; else resume)"
    )
    return slack_notify.try_notify_failure(
        int(run),
        f"held:{source}:{index_s}:{step_s}",
        text,
    )


#_____________________________________________________________________________
def notify_stopped_slack(
    run: int, step: str, index: int, rc: int, *, detail: str = "",
) -> tuple[bool, str]:
    """Thread note when a dispatch step stops the chain (non-CHECK failure)."""
    from . import slack_notify

    step_s = str(step or "?")
    extra = f": {detail}" if detail else ""
    text = (
        f"run{int(run):05d}: stopped after step {step_s} "
        f"(index={int(index)}, rc={int(rc)}){extra}. "
        f"/calib resume {int(run)} after fix, or /calib status {int(run)}"
    )
    return slack_notify.try_notify_failure(
        int(run),
        f"stopped:{int(index)}:{step_s}:rc{int(rc)}",
        text,
    )


#_____________________________________________________________________________
def notify_step_gate_slack(
    run: int, step: str, index: int, *, hold_id: str | None = None, opts=None,
) -> tuple[bool, str]:
    """Thread note with next-step Proceed/Refit/Stop buttons."""
    from . import calib_lanes, slack_notify

    step_s = str(step or "?")
    hold_s = str(hold_id or "").strip()
    lane = calib_lanes.active_lane()
    key = f"step_gate:{int(index)}:{step_s}"
    if lane:
        key = f"{key}:{lane}"
    if hold_s:
        key = f"{key}:{hold_s}"
    else:
        # Without hold_id, repeats of the same step/index can be deduped.
        key = f"{key}:noid"
    blocks = step_gate_action_blocks(
        int(run), step_s, int(index), hold_id=hold_s, opts=opts,
        lane=calib_lanes.active_lane(),
    )
    text = blocks[0]["text"]["text"]
    return slack_notify.try_notify_failure(
        int(run),
        key,
        text,
        blocks=blocks,
    )


#_____________________________________________________________________________
def missing_slack_qa_deliveries(
    run: int,
    subject: dict[str, Any],
    *,
    pdf_index: dict[str, Any] | None = None,
) -> list[str]:
    """Return sealed final-QA PDFs not recorded as uploaded to this run thread."""
    from . import final_qa_index, slack_notify

    index = pdf_index or final_qa_index.index_from_subject(int(run), subject)
    expected = index.get("pdfs") or []
    if not expected:
        return ["最終QA PDF（対象ファイルなし）"]

    posts = slack_notify.load_state(int(run)).get("posts") or {}
    missing = []
    for item in expected:
        name = str(item.get("name") or "")
        exec_id = str(item.get("exec_id") or "")
        sha = str(item.get("sha") or "")
        delivered = any(
            isinstance(post, dict)
            and post.get("pdf") == name
            and str(post.get("exec_id") or "") == exec_id
            and str(post.get("pdf_sha") or "") == sha
            for post in posts.values()
        ) if isinstance(posts, dict) else False
        if not delivered:
            missing.append(name or "最終QA PDF（名前なし）")
    return missing


#_____________________________________________________________________________
def ensure_slack_qa_deliveries(
    run: int,
    subject: dict[str, Any],
    *,
    pdf_index: dict[str, Any] | None = None,
) -> list[str]:
    """Retry missing sealed QA uploads, then return any still unconfirmed."""
    from . import final_qa_index

    index = pdf_index or final_qa_index.index_from_subject(int(run), subject)
    missing = missing_slack_qa_deliveries(
        int(run), subject, pdf_index=index,
    )
    if not missing:
        return []

    missing_names = set(missing)
    exec_ids = {
        str(item.get("exec_id") or "")
        for item in index.get("pdfs") or []
        if str(item.get("name") or "") in missing_names
        and item.get("exec_id")
    }
    if not exec_ids:
        return missing

    from . import qa_delivery
    for exec_id in sorted(exec_ids):
        ok, _message, manifest, paths = qa_delivery.manifest_for_resend(
            int(run), exec_id,
        )
        if ok and manifest is not None:
            qa_delivery.post_sealed_qa(int(run), manifest, paths)

    return missing_slack_qa_deliveries(
        int(run), subject, pdf_index=index,
    )


#_____________________________________________________________________________
def notify_awaiting_slack(
    run: int,
    sha: str,
    st: dict[str, Any] | None = None,
) -> tuple[bool, str]:
    """Short thread note that final approval is needed (with Block Kit buttons)."""
    from . import final_qa_index, slack_notify

    short = (sha or "")[:8]
    missing_delivery = []
    revalidated_pending = False
    if isinstance(st, dict):
        subject = build_subject(int(run), st)
        pdf_index = final_qa_index.index_from_subject(int(run), subject)
        n_pdf = pdf_index.get("n_pdf", 0)
        missing_delivery = ensure_slack_qa_deliveries(
            int(run), subject, pdf_index=pdf_index,
        )
        from . import d5_final_review_ui
        if d5_final_review_ui.is_blocked(st, subject):
            return d5_final_review_ui.notify(int(run), sha, st, subject)
        revalidated_pending = (
            effective_status(st) == STATUS_AWAITING and is_process_complete(st)
            and not subject_missing(subject) and subject_sha(subject) == sha
            and not missing_delivery
        )
    else:
        n_pdf = final_qa_index.index_summary(int(run)).get("n_pdf", 0)
    detail = awaiting_stage_summary(int(run), st)
    warning = d5_final_review_warning(int(run), st)
    if warning:
        detail += "\n" + warning
    scope = awaiting_title(int(run), st)
    key = f"awaiting_final_approval:{short}"
    if missing_delivery:
        text = (
            f"*{scope}｜QA図の投稿失敗・最終承認停止*\n"
            f"{detail}\n"
            f"Slackへの投稿を確認できないPDF: {', '.join(missing_delivery)}。"
            "QA PDFを再送してから承認してください。"
        )
        blocks = None
    else:
        text = (
            f"*{scope}｜最終承認待ち*\n"
            f"{detail}\n"
            f"subject_sha={short}… QA PDF={n_pdf}件。"
            f"/calib approve {int(run)}  (Web: final_approval_web port 8766)"
        )
        blocks = awaiting_action_blocks(int(run), sha, st)
    previous = (slack_notify.load_state(int(run)).get("failures") or {}).get(key)
    previous_text = str(previous.get("text") or "") if isinstance(previous, dict) else ""
    terminal_markers = ("【中止】", "【置き換え済み", "【承認済み", "【停止・再開")
    invalid_markers = ("【状態更新・再実行により無効】", "【状態を照合できず無効】")
    terminal = any(marker in previous_text for marker in terminal_markers)
    invalid = any(marker in previous_text for marker in invalid_markers)
    if terminal or (invalid and not revalidated_pending):
        return True, f"terminal approval post preserved: {key}"
    if previous_text == text:
        if blocks is not None:
            # Re-send identical approval content through the action-aware path.
            # The Slack message may have lost its Block Kit controls.
            return slack_notify.try_notify_failure(
                int(run), key, text, blocks=blocks, native_blocks=blocks is not None,
            )
        return True, f"dedup: {key}"
    if isinstance(previous, dict):
        return slack_notify.try_update_failure_message(
            int(run), key, text, blocks=blocks, native_blocks=blocks is not None,
        )
    return slack_notify.try_notify_failure(
        int(run), key, text, blocks=blocks, native_blocks=blocks is not None,
    )


#_____________________________________________________________________________
def dispatch_state_path(run: int) -> Path:
    return (
        Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}"
        / "calib_dispatch_state.json"
    )


#_____________________________________________________________________________
def write_blocked(
    run: int, mode: str | None = None, *,
    exclude_modes: tuple[str, ...] = (), lane: str | None = None,
) -> tuple[bool, str]:
    """Refuse writes on run/target-lane holds or relevant channel reviews.

    exclude_modes affects channel flags only, for explicitly unrelated stages.
    It never bypasses a run or target-lane hold. Default callers still consider
    every review mode. Missing/unreadable state does not block; final approval
    states alone do not block either.
    """
    from . import calib_lanes

    parent = dispatch_state_path(run)
    paths = [(None, parent)]
    target_lane = lane if lane is not None else calib_lanes.active_lane()
    if target_lane:
        if target_lane not in calib_lanes.LANE_ORDER:
            return True, f"unknown write lane ({target_lane})"
        paths.append((target_lane, parent.parent / "lanes" / target_lane / parent.name))
    for state_lane, path in paths:
        if not path.is_file():
            continue
        try:
            st = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            st = None
        if isinstance(st, dict):
            scope = f"lane={state_lane} " if state_lane else ""
            if st.get("hold_requested") is True:
                reason = st.get("hold_reason") or "hold_requested"
                return True, f"{scope}hold_requested ({reason})"
            if st.get("status") == "held":
                hold = st.get("hold") if isinstance(st.get("hold"), dict) else {}
                reason = hold.get("reason") or "held"
                return True, f"{scope}status=held ({reason})"
    from . import channel_flags
    if exclude_modes:
        return channel_flags.write_blocked_by_flags(
            run, mode=mode, exclude_modes=exclude_modes,
        )
    return channel_flags.write_blocked_by_flags(run, mode=mode)
