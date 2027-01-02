#!/usr/bin/env python3
"""Extract rough waveform features from the oscilloscope screenshots.

The screenshots are Tektronix MDO 800x480 JPEGs. Only the ch1 (yellow) trace inside the
graticule is used. Pixel geometry was read off sample images (graticule x 22-770, y 16-417,
~50 px/div vertically). The volts/div and time/div are NOT read from the image (no OCR), so
amplitudes are in screen divisions only.

Features (one row per image) are appended to results/spark/features.csv; already processed
files are skipped unless --redo is given.

  amp_div     max |trace - baseline| in divisions
  amp_up/dn   upward / downward extent in divisions
  clip        trace reaches the top/bottom of the graticule (saturated on screen)
  active_frac fraction of columns where the trace deviates from the baseline by > 0.3 div
  late_frac   same, restricted to the last 30 % of the screen (long tails / continuous noise)
  n_yellow    number of trace pixels
  menu        a menu bar is shown at the bottom of the screen
"""
import argparse
import os
from multiprocessing import Pool

import numpy as np
import pandas as pd
from PIL import Image

import sparklib

X0, X1 = 24, 755          # avoid ch label (left) and trigger-level arrow (right)
Y0, Y1 = 40, 412          # avoid trigger-position marker (top)
Y1_MENU = 362             # with the menu bar shown, info boxes start at y ~368
PX_PER_DIV = 50.
BASE_X1 = 120             # pre-trigger region used for the baseline
DEFAULT_BASE = 216
DEV_PX = 15               # 0.3 div


def features(fname):
    path = os.path.join(sparklib.SPARK_DIR, fname)
    try:
        a = np.asarray(Image.open(path).convert("RGB")).astype(np.int16)
    except Exception:
        return {"file": fname, "ok": 0}
    # menu bar: bright gray buttons at the bottom; the info boxes then move up into the graticule
    bot = a[430:478, :, :]
    gray = (np.abs(bot[..., 0] - bot[..., 2]) < 25) & (bot[..., 0] > 70)
    menu = int(gray.mean() > 0.3)
    y1 = Y1_MENU if menu else Y1
    r, g, b = a[..., 0], a[..., 1], a[..., 2]
    yel = (r > 150) & (g > 150) & (b < 110)
    sub = yel[Y0:y1, X0:X1]
    ys, xs = np.nonzero(sub)
    ys = ys + Y0
    pre = ys[xs < BASE_X1 - X0]
    base = float(np.median(pre)) if len(pre) > 10 else float(DEFAULT_BASE)
    out = {"file": fname, "ok": 1, "menu": menu, "base_px": base, "n_yellow": int(len(ys))}
    if len(ys) == 0:
        out.update(amp_up=0., amp_dn=0., amp_div=0., clip=0, active_frac=0., late_frac=0.)
    else:
        up = (base - ys.min()) / PX_PER_DIV
        dn = (ys.max() - base) / PX_PER_DIV
        dev = np.abs(ys - base) > DEV_PX
        cols = np.zeros(X1 - X0, dtype=bool)
        cols[xs[dev]] = True
        late = int(0.7 * (X1 - X0))
        out.update(amp_up=up, amp_dn=dn, amp_div=max(up, dn),
                   clip=int(ys.min() <= Y0 + 2 or ys.max() >= y1 - 2),
                   active_frac=float(cols.mean()), late_frac=float(cols[late:].mean()))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--redo", action="store_true", help="recompute all images")
    ap.add_argument("-j", "--jobs", type=int, default=8)
    args = ap.parse_args()

    out = sparklib.OUT_DIR / "features.csv"
    sp = sparklib.load_sparks()
    done = pd.DataFrame()
    if out.exists() and not args.redo:
        done = pd.read_csv(out)
    todo = sorted(set(sp["file"]) - set(done.get("file", [])))
    print(f"images: {len(sp)}, already done: {len(done)}, to process: {len(todo)}")
    if todo:
        with Pool(args.jobs) as p:
            new = pd.DataFrame(p.map(features, todo, chunksize=64))
        df = pd.concat([done, new], ignore_index=True)
        df = df.merge(sp[["file", "t"]], on="file", how="left", suffixes=("_old", ""))
        df = df.drop(columns=[c for c in df.columns if c.endswith("_old")]).sort_values("t")
        out.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out, index=False, float_format="%.4f")
        print(f"wrote {out}")


if __name__ == "__main__":
    main()
