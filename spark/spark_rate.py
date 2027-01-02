#!/usr/bin/env python3
"""Naive GEM spark rate = (# oscilloscope screenshots while HV on) / (HV-on live time).

HV on      : GEM ch0 VMon >= --von (default 2000 V), HV log samples with a gap > --max-gap s
             to the next sample carry no live time.
--gate     : additionally require the DAQ gate to be on (G_ON .. G_OFF/STOP in misc/comment.txt),
             for both the sparks and the live time (i.e. roughly "beam / data taking").
--cut      : pandas query on results/spark/features.csv (run spark_features.py first),
             e.g. --cut "amp_div > 1.5 and late_frac < 0.5". Images failing it are not counted.

Every screenshot is counted as one spark: no dead-time correction (saving takes ~1-2 s) and no
check that the image is a real discharge. Outputs go to results/spark/.

Examples:
  ./spark_rate.py
  ./spark_rate.py --since 2025-11-08 --until 2025-11-27 --by day set run --tag nov
  ./spark_rate.py --gate --cut "amp_div > 1.5" --tag gate_amp
"""
import argparse

import numpy as np
import pandas as pd

import sparklib

DAY = 86400
JST_OFF = 9 * 3600


def day_of(t):
    return ((np.asarray(t, dtype=float) + JST_OFF) // DAY).astype("int64").astype("datetime64[D]")


def week_of(t):
    d = day_of(t)
    # Monday of the week (1970-01-01 was a Thursday)
    return d - ((d.astype("int64") + 3) % 7).astype("timedelta64[D]")


def keys(by, t, vset, run):
    if by == "day":
        return day_of(t)
    if by == "week":
        return week_of(t)
    if by == "set":
        return (np.round(vset / 10.) * 10).astype(int)
    if by == "run":
        return run
    raise ValueError(by)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--von", type=float, default=2000., help="GEM ch0 VMon threshold for 'HV on' [V]")
    ap.add_argument("--max-gap", type=float, default=10., help="max HV-log sample gap counted as live [s]")
    ap.add_argument("--since", help="JST, e.g. 2025-11-08 or '2025-11-08 12:00'")
    ap.add_argument("--until", help="JST, exclusive")
    ap.add_argument("--gate", action="store_true", help="require DAQ G_ON as well")
    ap.add_argument("--run-comment", help="with --gate: only runs whose DAQ comment matches this regex"
                    " (case-insensitive), e.g. 'physics run|e72physics'")
    ap.add_argument("--cut", help="pandas query on features.csv to select real sparks")
    ap.add_argument("--by", nargs="+", default=["day", "set"], choices=["day", "week", "set", "run"])
    ap.add_argument("--tag", default="", help="suffix for output files")
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args()
    if ("run" in args.by or args.run_comment) and not args.gate:
        ap.error("--by run / --run-comment need --gate")

    t_lo = sparklib.parse_date(args.since) if args.since else -np.inf
    t_hi = sparklib.parse_date(args.until) if args.until else np.inf

    # -- HV live time --------------------------------------------------------
    hv = sparklib.load_hv()
    T = hv["t"]
    live = sparklib.hv_dt(hv, args.max_gap)
    on = (hv["gem_mon"] >= args.von) & (live > 0) & (T >= t_lo) & (T < t_hi)
    run_hv = np.full(len(T), -1)
    if args.gate:
        runs_all, gates = sparklib.load_daq()
        if args.run_comment:
            sel = runs_all.loc[runs_all["comment"].str.contains(args.run_comment, case=False, regex=True), "run"]
            gates = gates[gates["run"].isin(sel)].reset_index(drop=True)
            print(f"runs matching '{args.run_comment}': {len(sel)}  (gates: {len(gates)})")
        gi = sparklib.in_intervals(T, gates["t0"].to_numpy(), gates["t1"].to_numpy())
        on &= gi >= 0
        run_hv = np.where(gi >= 0, gates["run"].to_numpy()[np.clip(gi, 0, None)], -1)

    # -- sparks --------------------------------------------------------------
    sp = sparklib.load_sparks()
    sp = sp[(sp["t"] >= t_lo) & (sp["t"] < t_hi)].reset_index(drop=True)
    idx = sparklib.hv_index(hv, sp["t"].to_numpy(), args.max_gap)
    ic = np.clip(idx, 0, None)
    sp["gem_mon"] = np.where(idx >= 0, hv["gem_mon"][ic], np.nan)
    sp["gem_set"] = np.where(idx >= 0, hv["gem_set"][ic], np.nan)
    state = np.where(idx < 0, "no_hv_log", np.where(sp["gem_mon"] >= args.von, "hv_on", "hv_low"))
    sp["state"] = state
    sp["run"] = -1
    if args.gate:
        si = sparklib.in_intervals(sp["t"], gates["t0"].to_numpy(), gates["t1"].to_numpy())
        sp["run"] = np.where(si >= 0, gates["run"].to_numpy()[np.clip(si, 0, None)], -1)
        sp.loc[(sp["state"] == "hv_on") & (sp["run"] < 0), "state"] = "hv_on_no_gate"
    sp["pass_cut"] = True
    if args.cut:
        feat = pd.read_csv(sparklib.OUT_DIR / "features.csv")
        sel = set(feat.query(args.cut)["file"])
        sp["pass_cut"] = sp["file"].isin(sel)
    counted = (sp["state"] == "hv_on") & sp["pass_cut"]

    print(f"# HV on: GEM ch0 VMon >= {args.von:g} V" + ("  & DAQ gate on" if args.gate else "")
          + (f"  & cut: {args.cut}" if args.cut else ""))
    print("screenshots by HV state:", sp["state"].value_counts().to_dict())
    if args.cut:
        print("pass cut among hv_on:", int(counted.sum()), "/", int((sp["state"] == "hv_on").sum()))
    tot_h = live[on].sum() / 3600.
    n = int(counted.sum())
    print(f"TOTAL  n={n}  live={tot_h:.2f} h  rate={n / tot_h if tot_h else np.nan:.3f} /h")

    out_dir = sparklib.OUT_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    tag = f"_{args.tag}" if args.tag else ""
    sp.to_csv(out_dir / f"sparks{tag}.csv", index=False)

    tables = {}
    for by in args.by:
        kh = keys(by, T[on], hv["gem_set"][on], run_hv[on])
        live_h = pd.Series(live[on] / 3600.).groupby(kh).sum()
        c = sp[counted]
        ks = keys(by, c["t"].to_numpy(), c["gem_set"].to_numpy(), c["run"].to_numpy())
        cnt = pd.Series(1, index=range(len(c))).groupby(ks).sum()
        tb = pd.DataFrame({"n": cnt, "live_h": live_h}).fillna(0)
        tb["n"] = tb["n"].astype(int)
        tb["rate_per_h"] = np.where(tb["live_h"] > 0, tb["n"] / tb["live_h"], np.nan)
        tb["err"] = np.where(tb["live_h"] > 0, np.sqrt(tb["n"]) / tb["live_h"], np.nan)
        tb.index.name = by
        if by == "run":
            runs, _ = sparklib.load_daq()
            tb = tb.join(runs.set_index("run")["comment"])
        tb.to_csv(out_dir / f"rate_by_{by}{tag}.csv")
        tables[by] = tb
        print(f"\n# by {by}")
        with pd.option_context("display.max_rows", None, "display.width", 200,
                               "display.float_format", "{:.3f}".format,
                               "display.max_colwidth", 60):
            print(tb[tb["live_h"] > 0.01])
    print(f"\nwrote {out_dir}/rate_by_*{tag}.csv, sparks{tag}.csv")

    if not args.no_plot:
        plot(tables, sp, args, out_dir / f"spark_rate{tag}.pdf")


def plot(tables, sp, args, pdf_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    sparklib.apply_plot_settings()
    plt.rcParams["font.family"] = "DejaVu Serif"  # avoid missing-font warnings on the login node

    title = f"VMon >= {args.von:g} V" + (", gate" if args.gate else "") + (f", cut: {args.cut}" if args.cut else "")
    with PdfPages(pdf_path) as pdf:
        for by in ("day", "week"):
            if by not in tables:
                continue
            tb = tables[by][tables[by]["live_h"] > 0.1]
            x = pd.to_datetime(tb.index)
            fig, ax = plt.subplots(2, 1, figsize=(16, 10), sharex=True)
            ax[0].errorbar(x, tb["rate_per_h"], yerr=tb["err"], fmt="o", ms=5, capsize=2)
            ax[0].set_ylabel("spark rate [/h]")
            ax[0].set_title(f"spark rate by {by}  ({title})", fontsize=16)
            ax[1].bar(x, tb["live_h"], width=0.8 if by == "day" else 5)
            ax[1].set_ylabel("HV-on live [h]")
            fig.autofmt_xdate()
            pdf.savefig(fig)
            plt.close(fig)

        if "set" in tables:
            tb = tables["set"][tables["set"]["live_h"] > 0.5]
            fig, ax = plt.subplots(figsize=(14, 9))
            ax.errorbar(tb.index, tb["rate_per_h"], yerr=tb["err"], fmt="o", ms=6, capsize=2)
            for v, r in tb.iterrows():
                ax.annotate(f"{r['live_h']:.0f}h", (v, r["rate_per_h"]), fontsize=10,
                            xytext=(3, 3), textcoords="offset points")
            ax.set_xlabel("GEM ch0 V0Set [V]")
            ax.set_ylabel("spark rate [/h]")
            ax.set_title(f"spark rate vs GEM ch0 V0Set (live >= 0.5 h; {title})", fontsize=16)
            pdf.savefig(fig)
            plt.close(fig)

        # where do the screenshots fall in HV state, per day
        st = sp.assign(day=pd.to_datetime(day_of(sp["t"].to_numpy())))
        ct = st.groupby(["day", "state"]).size().unstack(fill_value=0)
        fig, ax = plt.subplots(figsize=(16, 8))
        bottom = np.zeros(len(ct))
        for col in ct.columns:
            ax.bar(ct.index, ct[col], bottom=bottom, width=0.8, label=col)
            bottom += ct[col].to_numpy()
        ax.set_ylabel("screenshots / day")
        ax.set_title("all screenshots by HV state at their time (no cut)", fontsize=16)
        ax.legend(fontsize=14)
        fig.autofmt_xdate()
        pdf.savefig(fig)
        plt.close(fig)
    print(f"wrote {pdf_path}")


if __name__ == "__main__":
    main()
