"""Index existing calib QA PDFs for final approval (#25). Does not rename files."""
from __future__ import annotations

from pathlib import Path
from typing import Any, Iterable, Optional

from . import config

_FAMILY_PATTERNS = {
    "hodo": (
        "hodo_*.pdf",
        "*_HDPRM_*.pdf",
        "*_PHC_*.pdf",
        "*_T0_Offset_*.pdf",
    ),
    "dc": (
        "BLC*_*.pdf",
    ),
    "d5": (
        "d5_pos_review_run*_*.pdf",
        "d5_plane_resi_qa_run*_*.pdf",
    ),
}


#_____________________________________________________________________________
def img_dir(run: int) -> Path:
    return Path(config.OUTPUT_DIR) / "img" / f"run{int(run):05d}"


#_____________________________________________________________________________
def _particle_tag(particle: Optional[str]) -> Optional[str]:
    if particle == "kaon":
        return "K"
    if particle == "pion":
        return "Pi"
    return None


#_____________________________________________________________________________
def list_qa_pdfs(
    run: int,
    *,
    particle: Optional[str] = None,
    families: Optional[Iterable[str]] = None,
) -> list[dict[str, Any]]:
    """List known QA PDFs under results/img/runXXXXX (no rename).

    Optional filters: calib particle (kaon/pion) and families (hodo/dc/d5).
    """
    root = img_dir(run)
    if not root.is_dir():
        return []
    fams = list(families) if families is not None else ["hodo", "dc", "d5"]
    tag = _particle_tag(particle)
    run_i = int(run)
    seen: set[Path] = set()
    rows: list[dict[str, Any]] = []
    for family in fams:
        patterns = _FAMILY_PATTERNS.get(family) or ()
        for pat in patterns:
            # Prefix run-scoped names where the pattern is relative.
            if pat.startswith("d5_"):
                glob_pat = pat.replace("run*", f"run{run_i:05d}", 1)
            else:
                glob_pat = f"run{run_i:05d}_{pat}"
            for path in sorted(root.glob(glob_pat)):
                if path in seen or not path.is_file():
                    continue
                if tag is not None and f"_{tag}.pdf" not in path.name:
                    continue
                seen.add(path)
                rows.append({
                    "name": path.name,
                    "path": str(path),
                    "mtime": path.stat().st_mtime,
                    "size": path.stat().st_size,
                    "family": family,
                })
    rows.sort(key=lambda r: r["name"])
    return rows


#_____________________________________________________________________________
def index_summary(
    run: int,
    *,
    particle: Optional[str] = None,
    families: Optional[Iterable[str]] = None,
) -> dict[str, Any]:
    pdfs = list_qa_pdfs(run, particle=particle, families=families)
    return {
        "run": int(run),
        "img_dir": str(img_dir(run)),
        "n_pdf": len(pdfs),
        "pdfs": pdfs,
        "particle": particle,
        "families": list(families) if families is not None else None,
    }


#_____________________________________________________________________________
def index_from_subject(
    run: int,
    subject: dict[str, Any],
) -> dict[str, Any]:
    """QA PDF index from subject-validated sealed outputs (required + checks_ok)."""
    pdfs: list[dict[str, Any]] = []
    for row in subject.get("qa_manifests") or []:
        if not isinstance(row, dict):
            continue
        if not row.get("required") or not row.get("checks_ok"):
            continue
        family = str(row.get("family") or "")
        for sealed in row.get("sealed") or []:
            if not isinstance(sealed, dict):
                continue
            name = sealed.get("name")
            if not name:
                continue
            pdfs.append({
                "name": name,
                "path": sealed.get("path"),
                "sha": sealed.get("sha"),
                "exec_id": sealed.get("exec_id") or row.get("exec_id"),
                "family": family,
                "mode": row.get("mode"),
                "chamber": row.get("chamber") or "",
                "sealed": True,
            })
    # The D5 pos_review remains the required subject artifact. The layer-residual
    # PDF is a supplemental review attachment: include it only when its sealed
    # manifest is bound to the same D5 input and DCGEO recorded by this subject.
    if "d5" in set(subject.get("families") or []):
        from . import d5_qa_slack, qa_session

        d5_decode = next((row for row in subject.get("decodes") or []
                          if isinstance(row, dict) and row.get("key") == "D5"), None)
        d5_geo = next((row for row in subject.get("params") or []
                       if isinstance(row, dict) and row.get("key") == "DCGEO"), None)
        current = d5_qa_slack.current_sealed_qa(
            int(run), "plane_resi_qa",
            kaon=subject.get("particle") == "kaon",
        )
        if (current is not None and d5_decode is not None and d5_geo is not None
                and d5_decode.get("token") == current[0].get("input_token")
                and d5_geo.get("sha") is not None):
            geom = Path(d5_geo.get("path") or "")
            params = list(current[0].get("params") or []) + list(
                current[0].get("params_written") or [])
            if any(isinstance(row, dict) and row.get("name") == geom.name
                   and row.get("sha") == d5_geo.get("sha") for row in params):
                manifest, paths = current
                for path in paths:
                    if not any(row.get("exec_id") == manifest.get("exec_id")
                               and row.get("name") == path.name for row in pdfs):
                        pdfs.append({
                            "name": path.name, "path": str(path),
                            "sha": qa_session.file_sha256(path),
                            "exec_id": manifest.get("exec_id"),
                            "family": "d5", "mode": "plane_resi_qa",
                            "sealed": True, "supplemental": True,
                        })
    pdfs.sort(key=lambda r: (str(r.get("exec_id") or ""), str(r.get("name") or "")))
    return {
        "run": int(run),
        "n_pdf": len(pdfs),
        "pdfs": pdfs,
        "source": "subject_sealed",
    }
