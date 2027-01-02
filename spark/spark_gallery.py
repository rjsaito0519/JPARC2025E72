#!/usr/bin/env python3
"""Contact sheet of oscilloscope screenshots for eye-checking (e.g. which ones are junk).

Selection is a pandas query on sparks.csv (from spark_rate.py) joined with features.csv
(from spark_features.py). Columns: file, t, state, gem_mon, gem_set, run, amp_div, amp_up,
amp_dn, clip, active_frac, late_frac, n_yellow, menu.

Examples:
  ./spark_gallery.py --query "state == 'hv_low' and gem_mon < 500" --tag hv_off
  ./spark_gallery.py --query "state == 'hv_on' and amp_div < 1.2" --random --tag on_small
"""
import argparse

import pandas as pd
from PIL import Image, ImageDraw

import sparklib


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--query", default="", help="pandas query on sparks+features")
    ap.add_argument("--sparks", default="sparks.csv", help="sparks csv in results/spark (from spark_rate.py)")
    ap.add_argument("-n", type=int, default=48, help="number of images")
    ap.add_argument("--cols", type=int, default=6)
    ap.add_argument("--random", action="store_true", help="random sample instead of the first n")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--scale", type=float, default=0.4)
    ap.add_argument("--tag", default="sel")
    args = ap.parse_args()

    sp = pd.read_csv(sparklib.OUT_DIR / args.sparks)
    ft = pd.read_csv(sparklib.OUT_DIR / "features.csv").drop(columns=["t"], errors="ignore")
    df = sp.merge(ft, on="file", how="left")
    if args.query:
        df = df.query(args.query)
    print(f"selected {len(df)} images")
    if len(df) == 0:
        return
    df = df.sample(min(args.n, len(df)), random_state=args.seed).sort_values("t") if args.random \
        else df.head(args.n)

    w, h = int(800 * args.scale), int(480 * args.scale)
    rows = (len(df) + args.cols - 1) // args.cols
    sheet = Image.new("RGB", (w * args.cols, (h + 14) * rows), "white")
    draw = ImageDraw.Draw(sheet)
    for k, (_, r) in enumerate(df.iterrows()):
        im = Image.open(sparklib.SPARK_DIR / r["file"]).convert("RGB").resize((w, h))
        x, y = (k % args.cols) * w, (k // args.cols) * (h + 14)
        sheet.paste(im, (x, y + 14))
        label = f"{r['file'][4:19]} {r['state']} V={r['gem_mon']:.0f} A={r['amp_div']:.1f}"
        draw.text((x + 2, y + 1), label, fill="black")
    out = sparklib.OUT_DIR / f"gallery_{args.tag}.png"
    sheet.save(out)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
