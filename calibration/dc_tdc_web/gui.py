"""BLC TDC adapter for the shared calibration GUI and its staged-write workflow."""
from __future__ import annotations

import copy
import hashlib
import json
import math
import threading
import time
from pathlib import Path

from calibration.mip_web.mip_web import App as SharedApp
from common.lib import calib_recovery, dc_tdc_tuning as tuning
from common.lib.calib_state_io import locked_path, write_json
from . import backend


class App(SharedApp):
    """Keep native DC validation; expose the same GUI contract used by Hodo."""

    def __init__(self, run, particle="K", detector="BLC1"):
        self.native = backend.App(run, particle)
        self.run, self.particle, self.mode = int(run), particle, "dc_tdc"
        self.detector, self.quantity = detector[:4], "tdc"
        if self.detector not in ("BLC1", "BLC2"):
            raise ValueError("invalid BLC detector")
        self.lane = "bcin" if self.detector == "BLC1" else "bcout"
        self.parameter_count, self.unit = 4, "TDC channel"
        self.allowed_functions, self.expected_step = ["erfc"], "dc_t0"
        self.stage_label = "DCTDC"
        self.base, self.work, self.token = self.native.base, self.native.work, self.native.token
        self.lock = threading.RLock()
        self.staging_path = self.base / f"dc_tdc_gui_{self.detector}_{particle}.json"
        self.root = self.native.input(self.detector)[1]
        self.hodo_group = None

    @property
    def preview_lock(self):
        return self.native.preview_lock

    @preview_lock.setter
    def preview_lock(self, value):
        self.native.preview_lock = value

    def channel(self, key):
        detector, plane, half = backend.key_parts(key)
        if not detector.startswith(self.detector):
            raise ValueError("detector/lane mismatch")
        return plane, half

    def channel_keys(self):
        return [f"{self.detector}{side}-{plane}-{half}"
                for side in ("a", "b") for plane in range(8) for half in ("lo", "hi")]

    def channel_label(self, key):
        self.channel(key)
        detector, plane, half = backend.key_parts(key)
        return f"{detector} plane{plane} wire " + ("0–15" if half == "lo" else "16–31")

    def target_app(self, key):
        self.channel(key)
        return self

    def validate_settings(self, settings):
        if settings.get("function") != "erfc" or settings.get("range_mode") != "fixed":
            raise ValueError("DCTDCは固定範囲のerfc fitを使用します")
        return {**tuning.validate_settings(settings), "function": "erfc", "range_mode": "fixed"}

    def lane_state(self):
        path = self.base / "lanes" / self.lane / "calib_dispatch_state.json"
        return path, calib_recovery.prefer_state(path, backend.read(path, {}))

    def fingerprint(self):
        _, state = self.lane_state()
        hold = state.get("hold") or {}
        try:
            source = self.native.fingerprint(self.detector)
        except OSError:
            source = "input unavailable"
        context = {key: state.get(key) for key in
                   ("run", "status", "step", "index", "stop_requested", "hold_requested",
                    "finished", "approval", "approval_mode", "calib_particle")}
        context["hold"] = {key: hold.get(key) for key in ("id", "decision")}
        rows = tuning.load(self.run, self.particle)["rows"]
        lane_settings = {key: row for key, row in rows.items() if key.startswith(self.detector)}
        data = [source, context, lane_settings]
        return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()

    def document(self):
        current = self.fingerprint()
        doc = backend.read(self.staging_path, {"fingerprint": current, "revision": 0,
                           "staged": {}, "receipts": {}, "job": None})
        job = doc.get("job") or {}
        if job.get("status") == "running":
            _, state = self.lane_state()
            hold = state.get("hold") or {}
            elapsed = time.time() - job["started_at"]
            if state.get("status") == "held" and hold.get("id") != job["hold_id"]:
                job.update(status="done" if hold.get("rc") == 0 else "failed",
                           message="再実行完了・Slackの新しいQAを確認してください" if hold.get("rc") == 0
                           else "再実行が要確認で停止しました。手直しを続けられます。SlackのQAも確認してください")
            elif (type(state.get("index")) is int and type(job.get("step_index")) is int
                  and state["index"] > job["step_index"] and state.get("step") != self.expected_step
                  and state.get("status") in ("running", "held", "done", "approved", "awaiting_final_approval")):
                job.update(status="done", message="DCTDCの再実行が完了しました。現在の較正段階をSlackで確認してください")
            elif (state.get("status") in ("done", "approved", "awaiting_final_approval")
                  and state.get("step") == self.expected_step and state.get("rc") == 0):
                job.update(status="done", message="DCTDC段階が終了しました。Slackで新しいQAを確認してください")
            elif (state.get("stop_requested") or state.get("hold_requested")
                  or hold.get("decision") == "stop"):
                job.update(status="failed", message="停止要求を確認しました。保存設定を保持し、自動では再開しません")
            elif state.get("status") in ("failed", "stopped") and (
                    hold.get("id") != job["hold_id"] or elapsed > 120):
                job.update(status="failed", message="再実行が停止しました。保存設定は保持しています。Slackとログを確認してください")
            elif (state.get("status") == "held" and hold.get("id") == job["hold_id"]
                  and hold.get("decision") is None and elapsed > 120):
                job.update(status="failed", message="保存済み設定による再実行の開始を確認できません。Slackと再開ログを確認してください")
            if job.get("status") != "running":
                doc.update(fingerprint=current, revision=doc["revision"] + 1)
                if job.get("settings_saved"):
                    doc["staged"], doc["receipts"] = {}, {}
                write_json(self.staging_path, doc)
        if doc["fingerprint"] != current and job.get("status") != "running":
            had_staged = bool(doc.get("staged"))
            doc.update(fingerprint=current, staged={}, receipts={}, revision=doc["revision"] + 1)
            doc["notice"] = ("入力・設定・確認gateが変わったため、以前の仮保存を破棄しました"
                             if had_staged else "現在の入力と確認gateに表示を更新しました")
            write_json(self.staging_path, doc)
        return doc

    def public(self, doc):
        native_state = self.native.state()
        try:
            _, _, hold = self.native.gate(self.detector)
            gate = {"hold_id": hold["id"], "can_write": True, "save_only": hold["save_only"],
                    "reason": "停止中です。設定の保存のみ可能で、自動では再開しません" if hold["save_only"] else ""}
        except (ValueError, OSError) as error:
            gate = {"hold_id": None, "can_write": False, "reason": str(error)}
        targets = [{"detector": chamber, "quantity": "tdc", "ready": any(
            row["ready"] and row["detector"].startswith(chamber) for row in native_state["targets"])}
            for chamber in ("BLC1", "BLC2")]
        return {"run": self.run, "particle": self.particle, "mode": self.mode,
                "detector": self.detector, "quantity": self.quantity, "title": "DCTDC",
                "parameter_count": 4, "parameter_labels": ["p0 · 振幅", "p1 · 立ち下がり位置",
                                                        "p2 · 幅", "p3 · 定数背景"],
                "units": self.unit, "allowed_functions": self.allowed_functions,
                "allowed_range_modes": ["fixed"], "targets": targets,
                "channel_keys": self.channel_keys(), "page_size": 16,
                "input_root": str(self.root), "fit_root": str(backend.config.OUTPUT_DIR / "root" /
                    f"run{self.run:05d}" / f"run{self.run:05d}_{self.detector}_TDC_{self.particle}.root"),
                "override_path": str(tuning.paths(self.run, self.particle)[0]),
                "fingerprint": doc["fingerprint"], "revision": doc["revision"],
                "staged": doc["staged"], "notice": doc.get("notice", ""),
                "job": doc.get("job"), "gate": gate, "hodo_group": None}

    @staticmethod
    def display_result(result):
        return {**result, "function": "erfc", "status": result.get("status", -1),
                "curve": result.get("curve") or []}

    def automatic(self, key, fingerprint=None):
        self.channel(key)
        return self.display_result(self.native.automatic(key, reevaluate=False))

    def initial_settings(self, result):
        limits = result["range"]
        parameters = result.get("parameters") or []
        if (len(parameters) != 4 or not all(isinstance(x, (int, float)) and math.isfinite(x) for x in parameters)
                or parameters[0] <= 0 or parameters[2] <= 0):
            histogram = result["histogram"]
            maximum = max(histogram["y"], default=1)
            peak = max(range(len(histogram["y"])), key=histogram["y"].__getitem__)
            parameters = [max(maximum / 2, 1), histogram["x"][peak], 2., 0.]
        return {"range": limits, "parameters": parameters, "function": "erfc", "range_mode": "fixed"}

    def overview(self, request):
        with self.lock, locked_path(self.staging_path):
            doc = self.document()
            self.require_current(request, doc)
            page = request.get("page", 0)
            if type(page) is not int or page not in (0, 1):
                raise ValueError("invalid page")
            channels = []
            for key in self.channel_keys()[page * 16:(page + 1) * 16]:
                result = self.automatic(key)
                hist = result["histogram"]
                channels.append({"key": key, "label": self.channel_label(key), "x": hist["x"],
                                 "counts": hist["y"], "bounds": hist["bounds"],
                                 "automatic": result, "readonly": bool(result.get("keep_existing"))})
            self.require_current(request, self.document())
            return {**self.public(doc), "channels": channels, "pages": 2, "page": page}

    def edit(self, request):
        with self.lock, locked_path(self.staging_path):
            doc = self.document()
            self.require_current(request, doc)
            key = request["key"]
            automatic = self.automatic(key)
            initial = self.initial_settings(automatic)
            committed = tuning.load(self.run, self.particle)["rows"].get(backend.histname(key, self.particle))
            baseline = ({**committed["settings"], "function": "erfc", "range_mode": "fixed"}
                        if committed else initial)
            chosen = doc["staged"].get(key, {}).get("settings") or baseline
            current = self.native.current_dctdc(key)
            note = automatic["origin"] + " / 面番号はROOTと同じ0始まり"
            note += " / 現行DCTDC: " + ", ".join(map(str, current["values"])) + f" ({current['wire_count']} wires)"
            return {**self.public(doc), "automatic": automatic, "initial": chosen,
                    "baseline": baseline, "automatic_initial": initial, "automatic_note": note,
                    "readonly": bool(automatic.get("keep_existing"))}

    def fit(self, request, curve_only=False):
        with self.lock, locked_path(self.staging_path):
            doc = self.document()
            self.require_current(request, doc)
            key = request["key"]
            self.channel(key)
            if self.automatic(key).get("keep_existing"):
                raise ValueError("hitなし・現行TDC値を保持します。設定変更は不要です")
            settings = self.validate_settings(request["settings"])
            native_settings = {name: settings[name] for name in ("range", "parameters")}
            if curve_only:
                bounds = self.automatic(key)["histogram"]["bounds"]
                if not bounds[0] <= settings["range"][0] < settings["range"][1] <= bounds[1]:
                    raise ValueError("範囲はヒストグラム内で指定してください")
                return {"function": "erfc", "curve": backend.curve(settings["parameters"], settings["range"]),
                        "t0": None, "success": False, "seed_only": True}
            gate = self.public(doc)["gate"]
            native_request = {"run": self.run, "particle": self.particle, "key": key,
                              "fingerprint": self.native.fingerprint(self.detector),
                              "hold_id": gate["hold_id"], "settings": native_settings}
            result = self.native.fit(native_request)
            self.require_current(request, self.document())
            result = {**self.display_result(result), "settings": settings, "parameters_updated": False}
            if result.get("receipt"):
                doc["receipts"] = {token: row for token, row in doc["receipts"].items() if row["key"] != key}
                doc["receipts"][result["receipt"]] = {"key": key, "settings": settings, "result": result,
                                                     "native_fingerprint": native_request["fingerprint"],
                                                     "gate_id": gate["hold_id"]}
                write_json(self.staging_path, doc)
            return result

    def review(self, request):
        with self.lock, locked_path(self.staging_path):
            doc = self.document()
            self.require_current(request, doc)
            rows = []
            for key, row in doc["staged"].items():
                committed = tuning.load(self.run, self.particle)["rows"].get(backend.histname(key, self.particle))
                before = ({**committed["settings"], "function": "erfc", "range_mode": "fixed"} if committed
                          else self.initial_settings(self.automatic(key)))
                changes = []
                for field in ("range", "parameters"):
                    for index, (old, new) in enumerate(zip(before[field], row["settings"][field])):
                        if old != new:
                            changes.append([f"p{index}" if field == "parameters" else ("下限", "上限")[index], old, new])
                rows.append({"key": key, "label": self.channel_label(key), "detector": self.detector,
                             "quantity": "tdc", "function": "erfc", "changes": changes})
            return {**self.public(doc), "rows": rows, "write_blockers": []}

    def write(self, request):
        with self.lock, locked_path(self.staging_path):
            doc = self.document()
            self.require_current(request, doc)
            if request.get("revision") != doc["revision"] or not doc["staged"]:
                raise ValueError("仮保存が変更されました。確認画面を開き直してください")
            state_path, state, gate = self.native.gate(self.detector)
            if request.get("hold_id") != gate["id"]:
                raise ValueError("承認待ちの対象が変わりました")
            revision = tuning.load(self.run, self.particle)["revision"]
            requests = []
            for key, row in doc["staged"].items():
                self.channel(key)
                requests.append({"run": self.run, "particle": self.particle, "key": key,
                    "fingerprint": row["native_fingerprint"], "hold_id": gate["id"],
                    "revision": revision, "receipt": row["result"]["receipt"]})
            doc["job"] = {"status": "running", "hold_id": gate["id"], "started_at": time.time(),
                          "step_index": state.get("index"), "settings_saved": False,
                          "message": "DCTDCの設定を保存しています"}
            write_json(self.staging_path, doc)
            try:
                saved = self.native.write({"requests": requests})
                doc["job"]["settings_saved"] = True
                if gate["save_only"]:
                    doc["job"].update(status="done", message=saved["message"])
                    doc["staged"], doc["receipts"] = {}, {}
                    doc["fingerprint"] = self.fingerprint()
                    doc["revision"] += 1
                else:
                    retry = {**requests[-1], "revision": saved["revision"]}
                    self.native.retry(retry)
                    doc["job"]["message"] = "DCTDCを再実行中。完了後にSlackの新しいQAで確認待ちになります"
            except Exception as error:
                doc["job"].update(status="failed",
                                  message=("設定は保存済みです。" if doc["job"]["settings_saved"] else "") + str(error))
                doc["fingerprint"] = self.fingerprint()
                if doc["job"]["settings_saved"]:
                    doc["staged"], doc["receipts"] = {}, {}
                    doc["revision"] += 1
            write_json(self.staging_path, doc)
            return self.public(doc)
