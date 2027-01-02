"""Shared helpers for the GEM spark-rate study.

Inputs (read only):
  - oscilloscope screenshots   data/spark/mdo_YYYYMMDD_HHMMSS[_mmm].jpg  (file name = save time, JST)
  - TPC CAEN HV log            data/monitor-tmp/caenhv-hyptpc.txt
      columns (share/caenhv-ctrl/src/NcursesTUI.cc):
      unix_time | Cathode V0Set VMon IMon | GEM ch0 V0Set VMon IMon | G0 (ch1) | GP (ch2) | GM (ch3)
  - DAQ comment log            hddaq/e72_2025nov/misc/comment.txt  (START / G_ON / G_OFF / STOP per run)

Nothing here writes to the input areas. Outputs go to results/spark, the HV-log cache to
<DATA_DIR>/spark_cache.
"""
import datetime as dt
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

project_root = Path(__file__).resolve().parent.parent
sys.path.append(str(project_root))
from common.lib import config  # noqa: E402

JST = dt.timezone(dt.timedelta(hours=9))

SPARK_DIR = project_root / "data" / "spark"
HV_LOG = project_root / "data" / "monitor-tmp" / "caenhv-hyptpc.txt"
DAQ_COMMENT = Path("/group/had/sks/E72/JPARC2025Nov/hddaq/e72_2025nov/misc/comment.txt")
OUT_DIR = config.OUTPUT_DIR / "spark"
CACHE_DIR = config.DATA_DIR / "spark_cache"   # HV-log cache is ~1.3 GB: keep it on group storage

HV_COLS = ["t",
           "cat_set", "cat_mon", "cat_i",
           "gem_set", "gem_mon", "gem_i",
           "g0_set", "g0_mon", "g0_i",
           "gp_set", "gp_mon", "gp_i",
           "gm_set", "gm_mon", "gm_i"]

SPARK_RE = re.compile(r"^mdo_(\d{8})_(\d{6})(?:_(\d{3}))?\.jpg$")


# -- spark images ------------------------------------------------------------
def load_sparks(spark_dir=SPARK_DIR):
    """DataFrame [file, t (unix, float), date] sorted by time."""
    rows = []
    for f in os.listdir(spark_dir):
        m = SPARK_RE.match(f)
        if not m:
            continue
        t = dt.datetime.strptime(m.group(1) + m.group(2), "%Y%m%d%H%M%S").replace(tzinfo=JST)
        ms = int(m.group(3)) / 1000. if m.group(3) else 0.
        rows.append((f, t.timestamp() + ms))
    df = pd.DataFrame(rows, columns=["file", "t"]).sort_values("t").reset_index(drop=True)
    df["date"] = pd.to_datetime(df["t"], unit="s", utc=True).dt.tz_convert("Asia/Tokyo").dt.date
    return df


# -- HV log ------------------------------------------------------------------
def load_hv(path=HV_LOG, use_cache=True):
    """HV log as a dict of numpy arrays (keys = HV_COLS), cached as npz."""
    path = Path(path)
    st = path.stat()
    cache = CACHE_DIR / f"hv_{st.st_size}_{int(st.st_mtime)}.npz"
    if use_cache and cache.exists():
        z = np.load(cache)
        return {k: z[k] for k in z.files}
    df = pd.read_csv(path, sep=r"\s+", header=None, names=HV_COLS,
                     on_bad_lines="skip", engine="c", dtype=np.float64)
    df = df.dropna().sort_values("t", kind="stable")
    hv = {k: df[k].to_numpy() for k in HV_COLS}
    hv["t"] = hv["t"].astype(np.int64)
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    for old in CACHE_DIR.glob("hv_*.npz"):
        old.unlink()
    np.savez(cache, **hv)
    return hv


def hv_index(hv, t, max_gap=10):
    """Index i of the HV sample covering time t (T[i] <= t < T[i+1], gap <= max_gap), else -1."""
    T = hv["t"]
    i = np.searchsorted(T, t, side="right") - 1
    ok = (i >= 0) & (i + 1 < len(T))
    ic = np.clip(i, 0, len(T) - 2)
    ok &= (T[ic + 1] - T[ic]) <= max_gap
    return np.where(ok, i, -1)


def hv_dt(hv, max_gap=10):
    """Live time carried by each HV sample (seconds to the next sample, 0 if the gap > max_gap)."""
    d = np.diff(hv["t"]).astype(float)
    d[(d <= 0) | (d > max_gap)] = 0.
    return np.append(d, 0.)


# -- DAQ runs ----------------------------------------------------------------
COMMENT_RE = re.compile(r"^(\d{4}) (\d\d/\d\d) (\d\d:\d\d:\d\d) \[RUN (\d+)\] (\S+?)\s*:\s?(.*)$")


def load_daq(path=DAQ_COMMENT):
    """Returns (runs, gates).

    runs : DataFrame [run, start, stop, comment] (unix times)
    gates: DataFrame [run, t0, t1]  -- G_ON .. next G_OFF/STOP intervals
    """
    runs = {}
    gates = []
    open_gate = {}
    with open(path, errors="replace") as f:
        for line in f:
            m = COMMENT_RE.match(line.rstrip("\n"))
            if not m:
                continue
            t = dt.datetime.strptime(f"{m.group(1)} {m.group(2)} {m.group(3)}",
                                     "%Y %m/%d %H:%M:%S").replace(tzinfo=JST).timestamp()
            r = int(m.group(4))
            tag = m.group(5).rstrip("*")
            d = runs.setdefault(r, {"run": r, "start": np.nan, "stop": np.nan, "comment": m.group(6)})
            if tag == "START":
                d["start"] = t
            elif tag == "STOP":
                d["stop"] = t
                d["comment"] = m.group(6)
                if r in open_gate:
                    gates.append((r, open_gate.pop(r), t))
            elif tag == "G_ON":
                open_gate[r] = t
            elif tag == "G_OFF" and r in open_gate:
                gates.append((r, open_gate.pop(r), t))
    runs = pd.DataFrame(list(runs.values())).sort_values("run").reset_index(drop=True)
    gates = pd.DataFrame(gates, columns=["run", "t0", "t1"]).sort_values("t0").reset_index(drop=True)
    return runs, gates


def in_intervals(t, t0, t1):
    """For each t, index of the [t0, t1] interval containing it (intervals sorted by t0), else -1."""
    t, t0, t1 = np.asarray(t, dtype=float), np.asarray(t0), np.asarray(t1)
    if len(t0) == 0:
        return np.full(len(t), -1)
    i = np.searchsorted(t0, t, side="right") - 1
    ic = np.clip(i, 0, len(t0) - 1)
    ok = (i >= 0) & (t <= t1[ic])
    return np.where(ok, i, -1)


# -- misc --------------------------------------------------------------------
def parse_date(s):
    """'2025-11-10' or '2025-11-10 12:00' (JST) -> unix time."""
    for fmt in ("%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M", "%Y-%m-%d"):
        try:
            return dt.datetime.strptime(s, fmt).replace(tzinfo=JST).timestamp()
        except ValueError:
            pass
    raise ValueError(f"cannot parse date: {s}")


def apply_plot_settings():
    import matplotlib.pyplot as plt
    for k, v in config.PLOT_SETTINGS.items():
        plt.rcParams[k] = v
