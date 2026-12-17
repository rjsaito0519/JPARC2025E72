"""Read-only D5 successor provenance for ledger and composite reference pins.

This does not approve BcIn's current subject or modify any state. It joins the
original BcIn approval to a later exact D5 approval for an explicitly described
ledger view; strict approval matching remains unchanged.
"""
from __future__ import annotations

import copy
import json
import re
from datetime import datetime
from pathlib import Path

from . import calib_approval, config, qa_session

BCIN_LABEL = "初期版承認済み・D5で最終調整済み"
CHAIN_LABEL = "較正完了（D5最終版承認済み）"
BCIN_APPROVAL = "初期版承認記録を保持・最終DCGEOはD5承認（BcIn単独の再承認ではない）"
_ALLOWED_MISSING = {
    "qa_input:dc:reso:bcin",
}


def _require(value):
    if not value:
        raise ValueError("D5/BcIn provenance is incomplete")


def _time(value):
    result = datetime.fromisoformat(str(value).replace("Z", "+00:00"))
    _require(result.tzinfo is not None)
    return result


def _read(path):
    result = json.loads(path.read_text())
    _require(isinstance(result, dict))
    return result


def _token(path):
    st = path.stat()
    return st.st_size, st.st_mtime_ns


def _param(subject, key):
    rows = [row for row in subject.get("params", []) if row.get("key") == key]
    _require(len(rows) == 1 and not rows[0].get("missing"))
    return rows[0]


def _qa(subject, mode):
    rows = [row for row in subject.get("qa_manifests", [])
            if row.get("family") == "dc" and row.get("chamber") == "bcin"
            and row.get("mode") == mode]
    _require(len(rows) == 1)
    return rows[0]


def _unchanged_initial_scope(saved, current):
    """Permit only the verified downstream geometry/decode/resi replacement."""
    a = copy.deepcopy(calib_approval._approval_comparison_subject(saved))
    b = copy.deepcopy(calib_approval._approval_comparison_subject(current))
    _require(not a.get("missing") and not a.get("unverified")
             and not a.get("open_channel_flags"))
    _require(set(b.get("missing") or []) <= _ALLOWED_MISSING
             and not b.get("unverified") and not b.get("open_channel_flags"))
    _require(a.get("families") == b.get("families") == ["dc"])
    _require(a.get("qa_final") == b.get("qa_final")
             == [{"family": "dc", "mode": "reso", "chamber": "bcin"}])
    for key in ("DCTDC", "DCDRFT"):
        _require(_param(a, key) == _param(b, key))
    old_geo, new_geo = _param(a, "DCGEO"), _param(b, "DCGEO")
    _require(old_geo.get("name") == new_geo.get("name")
             and old_geo.get("path") == new_geo.get("path"))
    for geo in (old_geo, new_geo):
        scope = geo.get("scope") or {}
        _require(scope.get("chamber") == "BcIn" and scope.get("row_count", 0) > 0
                 and scope.get("sha256") == geo.get("sha"))
    _require(old_geo["scope"]["row_count"] == new_geo["scope"]["row_count"])
    for doc in (a, b):
        _require(len(doc.get("decodes", [])) == 1
                 and doc["decodes"][0].get("key") == "BcIn"
                 and not doc["decodes"][0].get("missing"))
        _require(_qa(doc, "reso").get("required") is True)
        _require(_qa(doc, "resi").get("required") is True)
        _require(_qa(doc, "resi").get("checks_ok") is True)
        # reso must remain the original sealed book, not an unrelated later fit.
        _qa(doc, "reso").pop("checks_ok", None)
        doc["qa_manifests"] = [row for row in doc["qa_manifests"]
                               if not (row.get("family") == "dc"
                                       and row.get("chamber") == "bcin"
                                       and row.get("mode") == "resi")]
        doc["params"] = [row for row in doc["params"] if row.get("key") != "DCGEO"]
        doc.pop("decodes", None)
        doc.pop("missing", None)
    _require(a == b)


def _successor_subject_sha(subject, approved_geo_sha):
    """Stable identity for BcIn under the verified D5 BLC scope."""
    value = copy.deepcopy(subject)
    rows = [row for row in value.get("params", []) if row.get("key") == "DCGEO"]
    _require(len(rows) == 1)
    rows[0]["sha"] = approved_geo_sha
    return calib_approval.subject_sha(value)


def _sealed(manifest, run, particle):
    _require(manifest.get("outputs")
             and all(row.get("sha") for row in manifest["outputs"]))
    ok, _, paths = qa_session.resolve_sealed_outputs(
        manifest, run=run, mode=manifest["meta"]["mode"], particle=particle,
    )
    _require(ok and paths)
    return [qa_session.file_sha256(path) for path in paths]


def derive(run, snapshot, *, folder=None, subject_builder=None):
    """Return evidence or None, without writes, subprocesses or network calls."""
    lanes = snapshot.get("lanes") or {}
    bcin, d5 = lanes.get("bcin") or {}, lanes.get("d5") or {}
    if (not snapshot.get("consistent") or bcin.get("status") != "approved"
            or d5.get("status") != "approved" or d5.get("approval") != "照合済み"
            or bcin.get("approval") != "版不一致・要確認"
            or any(row.get("error") or row.get("unverified") for row in (bcin, d5))
            or set(bcin.get("missing") or []) - _ALLOWED_MISSING
            or d5.get("missing") or bcin.get("rc") != 0 or d5.get("rc") != 0):
        return None
    run = int(run)
    folder = Path(folder) if folder is not None else Path(config.OUTPUT_DIR) / "calib" / f"run{run:05d}"
    builder = subject_builder or calib_approval.build_subject
    try:
        bp = folder / "lanes/bcin/calib_dispatch_state.json"
        dp = folder / "lanes/d5/calib_dispatch_state.json"
        pp = folder / "progress.jsonl"
        before = [_token(path) for path in (bp, dp, pp)]
        bs, ds = _read(bp), _read(dp)
        _require(bs.get("status") == ds.get("status") == "approved"
                 and bs.get("rc") == ds.get("rc") == 0)
        ba, da = bs["approval"], ds["approval"]
        saved = ba["subject"]
        _require(calib_approval.subject_sha(saved) == ba["subject_sha"])
        current, final = builder(run, bs), builder(run, ds)
        _require(calib_approval.subject_sha(current) == bcin["version"]
                 and calib_approval.subject_sha(final) == d5["version"])
        _require(current == builder(run, bs) and final == builder(run, ds))
        _require(calib_approval.subject_sha(da["subject"]) == da["subject_sha"]
                 and calib_approval.approval_subject_matches(da, final))
        _require(not final.get("missing") and not final.get("unverified")
                 and not final.get("open_channel_flags") and final.get("families") == ["d5"])
        _require(current.get("particle") == final.get("particle")
                 and current.get("suffix") == final.get("suffix"))
        _unchanged_initial_scope(saved, current)
        approved_at, final_at = _time(ba["at"]), _time(da["at"])
        _require(approved_at < final_at and da.get("via") in ("slack", "web", "cli")
                 and ba.get("via") in ("slack", "web", "cli"))
        geo = _param(final, "DCGEO")
        _require(qa_session.file_sha256(Path(geo["path"])) == geo["sha"])
        resi_row = _qa(current, "resi")
        resi = _read(folder / "qa_manifests" / resi_row["manifest"])
        meta = resi["meta"]
        _require(resi.get("run") == run and meta.get("family") == "dc"
                 and meta.get("mode") == "resi" and meta.get("bcin") is True
                 and meta.get("particle") == final["particle"]
                 and meta.get("fit_rc") in (0, 1, 2))
        _require(resi.get("input_token") == current["decodes"][0]["token"]
                 == resi_row.get("input_token"))
        declared = (meta.get("dcgeo_scope") or {}).get("chambers", {}).get("BcIn")
        scope = _param(current, "DCGEO")["scope"]
        _require(declared == {"row_count": scope["row_count"], "sha256": scope["sha256"]})
        _sealed(resi, run, final["particle"])
        final_rows = [row for row in final.get("qa_manifests") or []
                      if row.get("family") == "d5" and row.get("mode") == "pos_review"
                      and row.get("required") is True and row.get("final") is True
                      and row.get("checks_ok") is True]
        _require(len(final_rows) == 1)
        pos = _read(folder / "qa_manifests" / final_rows[0]["manifest"])
        _sealed(pos, run, final["particle"])
        _require(pos["meta"].get("family") == "d5"
                 and pos["meta"].get("mode") == "pos_review"
                 and pos["meta"].get("particle") == final["particle"]
                 and pos.get("input_token") == final_rows[0]["input_token"])
        resi_finished = _time(resi["finished_at"])
        pos_finished = _time(pos["finished_at"])
        ordered_qa_chain = approved_at < resi_finished <= pos_finished < final_at
        proof = final_rows[0].get("dcgeo_scope_equivalence") or {}
        if proof:
            approved_geo_sha = str(proof.get("approved_raw_sha") or "")
            embedded_sha = str(proof.get("approved_raw_sha256") or "")
            _require(proof.get("schema") == 1 and len(approved_geo_sha) in (16, 64)
                     and len(embedded_sha) == 64 and embedded_sha.startswith(approved_geo_sha))
        else:
            approved_geo_sha = str(geo["sha"])
            embedded_sha = ""
        def manifest_geo_pin(manifest, field):
            entries = [row for row in manifest.get(field) or []
                       if isinstance(row, dict) and row.get("name") == geo["name"]]
            if len(entries) != 1:
                return None
            entry = entries[0]
            pin = str(entry.get("sha") or "")
            expected_role = "fit_input" if field == "params" else "written"
            if (entry.get("path") != geo["path"] or entry.get("role") != expected_role
                    or len(pin) not in (16, 64)
                    or not re.fullmatch(r"[0-9a-f]+", pin)):
                return None
            return pin

        def approved_geo_pin(pin):
            if not pin:
                return False
            return embedded_sha.startswith(pin) if embedded_sha else pin == approved_geo_sha

        def pinned_geo_sha(manifest):
            return approved_geo_pin(manifest_geo_pin(manifest, "params"))

        resi_input = manifest_geo_pin(resi, "params")
        resi_output = manifest_geo_pin(resi, "params_written")
        if proof:
            # Scope equivalence is permitted only for the D5 ROOT whose embedded
            # geometry and token were independently pinned above. Both BLC scope
            # snapshots must also agree between the resi output and D5 approval.
            proof_scopes = proof.get("scopes") or {}
            declared_scopes = (meta.get("dcgeo_scope") or {}).get("chambers") or {}
            from . import dcgeo_scope
            current_scopes = dcgeo_scope.snapshot(geo["path"])
            scoped_successor = (
                proof.get("input_token") == pos.get("input_token")
                and set(proof_scopes) == {"BcIn", "BcOut"}
                and proof_scopes == declared_scopes
                and proof_scopes == {key: current_scopes[key] for key in ("BcIn", "BcOut")}
            )
            input_matches = bool(resi_input)
            output_matches = (approved_geo_pin(resi_output)
                              or bool(approved_geo_pin(resi_input)
                                      and scoped_successor and resi_output))
        else:
            input_matches = bool(resi_input)
            output_matches = approved_geo_pin(resi_output)

        retained_failed_fit = meta.get("fit_rc") == 1
        if retained_failed_fit:
            # A failed resi is traceable only when the writer recorded the same
            # well-formed input and output pin, proving that the parameter stayed put.
            _require("params_written" in resi and resi_input and resi_output
                     and resi_input == resi_output)
        if "params_written" not in resi:
            # Only genuinely old manifests without the field may use exact input
            # pinning as their output evidence; malformed/present fields fail closed.
            output_matches = (meta.get("fit_rc") == 0 and approved_geo_pin(resi_input))
        pos_geo_pin = manifest_geo_pin(pos, "params")
        same_geometry_noop_resi = (
            meta.get("fit_rc") == 0
            and "params_written" in resi
            and bool(resi_input)
            and resi_input == resi_output == pos_geo_pin
            and approved_geo_pin(resi_input)
        )
        _require(input_matches and output_matches and pinned_geo_sha(pos))
        # A plane QA book may be repeated for the same D5 pass and immutable input.
        # Keep all bound, sealed records and use the latest one for the chain proof.
        layers = []
        for path in (folder / "qa_manifests").glob("*.json"):
            man = _read(path)
            mm = man.get("meta") or {}
            if (mm.get("family") == "d5" and mm.get("mode") == "plane_resi_qa"
                    and mm.get("particle") == final["particle"]
                    and mm.get("d5_pass") == pos["meta"].get("d5_pass")
                    and man.get("input_token") == pos["input_token"]
                    and _time(pos["finished_at"]) <= _time(man["started_at"])
                    <= _time(man["finished_at"]) < final_at
                    and pinned_geo_sha(man)):
                _sealed(man, run, final["particle"])
                layers.append(man)
        _require(layers)
        layers.sort(key=lambda row: _time(row["finished_at"]))
        layer = layers[-1]
        progress = [json.loads(line) for line in pp.read_text().splitlines() if line.strip()]
        records = [row for row in progress if row.get("lane") == "d5"
                   and row.get("step") == "d5_align"]
        allowed_join_statuses = ("stopped",) if retained_failed_fit else ("running", "done")
        joins = [row for row in records
                 if re.fullmatch(r"(?:bcin_resi|resi)\[pass=\d+\]", str(row.get("stage")))
                 and row.get("rc") == meta["fit_rc"]
                 and row.get("status") in allowed_join_statuses
                 and resi_finished <= _time(row["at"]) < pos_finished]
        if ordered_qa_chain and joins:
            chain_verified = True
        else:
            # Some native runs seal pos_review before the final BcIn consistency
            # check or record the verification under d5_align_verify. Accept that
            # only for a successful no-op resi whose input, written geometry, and
            # approved D5 geometry pins are identical, followed by native verify,
            # BcIn verify and same-pass position success.
            verify_resi = [row for row in progress
                           if row.get("lane") == "d5"
                           and row.get("step") == "d5_align_verify"
                           and re.fullmatch(r"resi\[pass=\d+\]", str(row.get("stage")))
                           and row.get("rc") == 0 and row.get("status") == "done"
                           and resi_finished <= _time(row["at"]) < final_at]
            pass_number = pos["meta"].get("d5_pass")
            bcin_verifies = [row for row in records
                             if row.get("stage") == f"bcin_verify[pass={pass_number}]"
                             and row.get("rc") == 0 and row.get("status") == "done"
                             and resi_finished <= _time(row["at"]) < final_at]
            pos_successes = [row for row in records
                             if row.get("stage") == f"pos[pass={pass_number}]"
                             and row.get("rc") == 0 and row.get("status") == "done"
                             and _time(layer["finished_at"]) <= _time(row["at"]) < final_at]
            chain_verified = same_geometry_noop_resi and any(
                _time(check["at"]) <= _time(bcin_check["at"]) <= _time(position["at"])
                for check in verify_resi for bcin_check in bcin_verifies
                for position in pos_successes
            )
        successes = [row for row in records
                     if row.get("stage") == f"pos[pass={pos['meta']['d5_pass']}]"
                     and row.get("rc") == 0 and row.get("status") == "done"
                     and _time(layer["finished_at"]) <= _time(row["at"]) < final_at]
        _require(chain_verified and successes)
        success_time = max(_time(row["at"]) for row in successes)
        _require(not any(row.get("lane") == "d5" and row.get("rc") in (1, 3)
                         and _time(row["at"]) > success_time for row in progress))
        _require(before == [_token(path) for path in (bp, dp, pp)])
        _require(current == builder(run, bs) and final == builder(run, ds))
        manifest_pins = []
        for name, manifest in [(resi_row["manifest"], resi),
                               (final_rows[0]["manifest"], pos),
                               (layer["exec_id"] + ".json", layer)]:
            path = folder / "qa_manifests" / name
            manifest_pins.append({
                "exec_id": manifest["exec_id"], "mode": manifest["meta"]["mode"],
                "manifest": name, "sha": qa_session.file_sha256(path),
                "input_token": manifest["input_token"],
                "output_shas": [{"name": row["name"], "sha": row["sha"]}
                                for row in manifest["outputs"]],
            })
        return {
            "schema": 1, "kind": "bcin_initial_approval_then_d5_adjustment",
            "initial_bcin_approval_sha": ba["subject_sha"], "initial_bcin_approved_at": ba["at"],
            "d5_approval_sha": da["subject_sha"], "d5_approved_at": da["at"],
            "current_bcin_subject_sha": bcin["version"],
            "current_bcin_successor_scope_sha": _successor_subject_sha(current, approved_geo_sha),
            "current_bcin_decode_token": resi["input_token"],
            "bcin_resi_exec_id": resi["exec_id"], "bcin_resi_fit_rc": meta["fit_rc"],
            "d5_pos_exec_id": pos["exec_id"], "d5_layer_exec_id": layer["exec_id"],
            "same_geometry_noop_resi_rechecked": bool(not ordered_qa_chain and chain_verified),
            "parameters": [_param(current, "DCTDC"), _param(current, "DCDRFT"),
                           {**geo, "sha": approved_geo_sha}],
            "d5_dcgeo_scope_equivalence": copy.deepcopy(proof) if proof else None,
            "independent_current_bcin_approval": False, "manifest_pins": manifest_pins,
        }
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return None


def display_view(snapshot, evidence):
    """Project known provenance while preserving the caller's raw snapshot."""
    if not evidence:
        return snapshot
    view = copy.deepcopy(snapshot)
    row = view["lanes"]["bcin"]
    row["approval_raw"] = row.get("approval")
    row["approval"] = BCIN_APPROVAL
    row["label"] = BCIN_LABEL
    row["provenance"] = evidence
    row["missing_raw"] = row.get("missing") or []
    row["missing"] = []
    states = list(view["lanes"].values())
    parent = view.get("parent") or {}
    # An active coordinator may repeat the old BcIn QA mismatch after D5
    # has been approved. Suppress only that duplicate heading, with exact
    # current DC parameter pins; preserve all raw approval/missing fields.
    pins = evidence.get("parameters") or []
    observed = {p.get("key"): p for p in parent.get("parameters") or []}
    parent_bcin_duplicate = (
        parent.get("status") in ("running", "pending", "queued")
        and parent.get("approval") == "未承認"
        and parent.get("missing") == ["qa_input:dc:reso:bcin"]
        and not parent.get("error") and not parent.get("unverified")
        and {p.get("key") for p in pins} == {"DCTDC", "DCDRFT", "DCGEO"}
        and all(not observed.get(p["key"], {}).get("missing")
                and p.get("path") and p.get("sha")
                and all(observed.get(p["key"], {}).get(k) == p[k]
                        for k in ("path", "sha")) for p in pins)
    )
    if parent.get("status") in ("running", "pending", "queued", "held", "stopped", "failed", "error", "unknown"):
        states.append(parent)
    complete_scope = {"bcin", "bcout", "d5"} <= set(view["lanes"])
    if complete_scope and all(s.get("status") == "approved" and not s.get("error") and not s.get("missing")
           and not s.get("unverified")
           and (s.get("approval") == "照合済み" or s is row) for s in states):
        view["label"] = CHAIN_LABEL
    else:
        # The old global label may include the expected BcIn-only difference.
        # Keep every unrelated active, incomplete, failed or uncertain state.
        labels = []
        if not complete_scope:
            labels.append("未確認（DC・D5工程記録が不足）")
        if any(s.get("status") in ("failed", "error") for s in states):
            labels.append("失敗あり")
        if any(s.get("status") in ("running", "pending", "queued") for s in states):
            labels.append("実行中/待機中")
        if any(s.get("status") in ("held", "stopped") for s in states):
            labels.append("保留/停止あり")
        if any(s.get("status") in ("awaiting_final_approval", "finished") for s in states):
            labels.append("処理完了・最終確認待ち")
        if any(s is not row and ("要確認" in s.get("approval", "")
                                or (s.get("missing") and not (s is parent and parent_bcin_duplicate))
                                or s.get("unverified") or s.get("error")
                                or s.get("status") == "unknown") for s in states):
            labels.append("承認対象差分あり")
        view["label"] = " / ".join(labels) or snapshot["label"]
    return view
