"""HypTPC slow-monitor overview for a span of physics runs: gas, HV stability, spark rate.

Inputs (read only): pg-monitor daily CSV dumps (data/pg-monitor/csv/<table>/<table>_YYYY-MM-DD.csv.gz)
  gl840 logger2 : ch02 diff. pressure [Pa], ch03 O2 [ppm], ch04 dew point [degC], ch09 room temp [degC]
                  H2O [ppm] = 3.425e13 * exp(-6137 / (Td + 273.15))  (same formula as Grafana Gas.json)
  massflow      : Ar flow fmon, 192.168.20.14 = input, 192.168.20.17 = output
  caenhv        : caenhv3 slot0 ch0 GEM, ch1 GG0, ch2 GG+, ch3 GG-; slot2 ch0 Cathode
  acc           : MR power, spill length (beam context)
plus the spark images (data/spark) and the DAQ comment log (gates of the physics runs).

Physics run = comment matches --run-comment and run number in --runs. "Gate" = G_ON .. G_OFF/STOP.
Sparks are counted when GEM VMon >= --von at the nearest HV sample (<= 10 s away).

Outputs: one multi-page PDF in results/img/run00000/tpc_slowmon/, a per-run table (CSV) in
/group/had/sks/Users/sryuta/tmp/tpc_slowmon/run00000/ with the same basename.

    python3 spark/tpc_slowmon.py --runs 2263-2471 --tag 735_1114_1117
"""
import argparse
import datetime as dt
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.backends.backend_pdf import PdfPages

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sparklib as sl  # noqa: E402

PG_DIR = sl.project_root / "data" / "pg-monitor" / "csv"
IMG_DIR = sl.config.OUTPUT_DIR / "img" / "run00000" / "tpc_slowmon"
TAB_DIR = sl.config.WORK_DIR / "tpc_slowmon" / "run00000"

HV_CH = [(0, 0, "GEM"), (0, 1, "GG0"), (0, 2, "GG+"), (0, 3, "GG-"), (2, 0, "Cathode")]


# -- loaders -----------------------------------------------------------------
def to_unix(s):
    # pandas >= 3 may store microseconds, so do not assume ns in astype("int64")
    t = pd.to_datetime(s, format="ISO8601", utc=True)
    return (t - pd.Timestamp(0, tz="UTC")).dt.total_seconds().to_numpy()


def read_days(table, t0, t1, usecols, query=None):
    d0 = dt.datetime.fromtimestamp(t0, sl.JST).date() - dt.timedelta(days=1)
    d1 = dt.datetime.fromtimestamp(t1, sl.JST).date()
    out = []
    d = d0
    while d <= d1:
        f = PG_DIR / table / f"{table}_{d.isoformat()}.csv.gz"
        if f.exists():
            df = pd.read_csv(f, usecols=usecols)
            if query is not None:
                df = df.query(query)
            out.append(df)
        d += dt.timedelta(days=1)
    if not out:
        return pd.DataFrame(columns=usecols + ["t"])
    df = pd.concat(out, ignore_index=True)
    df["t"] = to_unix(df["timestamp"])
    df = df.drop(columns="timestamp")
    return df[(df.t >= t0) & (df.t <= t1)].sort_values("t").reset_index(drop=True)


def load_all(t0, t1):
    gas = read_days("gl840", t0, t1,
                    ["timestamp", "ip_address", "ch02_value", "ch03_value", "ch04_value", "ch09_value"],
                    "ip_address.str.startswith('logger2')")
    gas = gas.rename(columns={"ch02_value": "dp", "ch03_value": "o2",
                              "ch04_value": "td", "ch09_value": "troom"})
    gas["h2o"] = 3.425e13 * np.exp(-6137. / (gas.td + 273.15))
    flow = read_days("massflow", t0, t1, ["timestamp", "hostname", "fmon"])
    hv = read_days("caenhv", t0, t1,
                   ["timestamp", "ip_address", "board_slot", "channel", "v0set", "vmon", "imon",
                    "channel_status"], "ip_address == 'caenhv3'")
    acc = read_days("acc", t0, t1, ["timestamp", "mr_power", "sx_splen"])
    thr = read_days("spark", t0, t1, ["timestamp", "threshold"])
    return gas, flow, hv, acc, thr


# -- helpers -----------------------------------------------------------------
def gate_mask(t, gates):
    return sl.in_intervals(t, gates.t0.to_numpy(), gates.t1.to_numpy()) >= 0


def live_on(t, on, max_gap=10.):
    """Per-sample dt (to next sample, 0 if gap > max_gap), counted only where on."""
    d = np.diff(t, append=t[-1] if len(t) else 0.)
    d[d > max_gap] = 0.
    return np.where(on, d, 0.)


def stats(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return dict(n=0, mean=np.nan, std=np.nan, p01=np.nan, p99=np.nan, min=np.nan, max=np.nan)
    return dict(n=len(x), mean=x.mean(), std=x.std(), p01=np.percentile(x, 1),
                p99=np.percentile(x, 99), min=x.min(), max=x.max())


def jst(t):
    return pd.to_datetime(np.asarray(t), unit="s", utc=True).tz_convert("Asia/Tokyo").tz_localize(None)


def shade(ax, gates):
    for a, b in zip(gates.t0, gates.t1):
        ax.axvspan(jst([a])[0], jst([b])[0], color="tab:green", alpha=0.12, lw=0)


def bin_minmax(t, x, width=60.):
    """Mean/min/max per time bin (for readable plots of 1 Hz data)."""
    if len(t) == 0:
        return np.array([]), np.array([]), np.array([]), np.array([])
    k = np.floor(t / width).astype(np.int64)
    g = pd.DataFrame({"k": k, "x": x}).groupby("k")["x"]
    a = g.agg(["mean", "min", "max"])
    return (a.index.to_numpy() + 0.5) * width, a["mean"].to_numpy(), a["min"].to_numpy(), a["max"].to_numpy()


def fmt_time(ax):
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%m/%d\n%H:%M"))


# -- main --------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", default="2263-2471", help="run range a-b (physics runs inside it)")
    ap.add_argument("--run-comment", default=r"physics run|e72physics", help="regex on the run comment")
    ap.add_argument("--von", type=float, default=2000., help="GEM VMon [V] counted as HV on")
    ap.add_argument("--tag", default=None, help="file-name tag (default: runs range)")
    args = ap.parse_args()

    r0, r1 = (int(x) for x in args.runs.split("-"))
    runs, gates = sl.load_daq()
    phys = runs[(runs.run >= r0) & (runs.run <= r1)
                & runs.comment.str.contains(args.run_comment, case=False, regex=True, na=False)]
    gates = gates[gates.run.isin(phys.run)].reset_index(drop=True)
    if gates.empty:
        sys.exit("no physics-run gates in the range")
    t0 = min(phys.start.min(), gates.t0.min()) - 1800.
    t1 = max(phys.stop.max(), gates.t1.max()) + 1800.
    tag = args.tag or f"r{r0}_{r1}"
    base = f"tpc_slowmon_{tag}_run00000"

    gas, flow, hv, acc, thr = load_all(t0, t1)
    sp = sl.load_sparks()
    sp = sp[(sp.t >= t0) & (sp.t <= t1)].reset_index(drop=True)

    # GEM HV on / gate live time and spark attribution
    gem = hv[(hv.board_slot == 0) & (hv.channel == 0)].reset_index(drop=True)
    gt = gem.t.to_numpy()
    gon = gem.vmon.to_numpy() >= args.von
    ingate = gate_mask(gt, gates)
    live = live_on(gt, gon & ingate)
    i = np.clip(np.searchsorted(gt, sp.t.to_numpy()), 1, len(gt) - 1)
    j = np.where(np.abs(gt[i - 1] - sp.t) < np.abs(gt[i] - sp.t), i - 1, i)
    near = np.abs(gt[j] - sp.t.to_numpy()) <= 10.
    sp["hv_on"] = near & gon[j]
    sp["gate_run"] = -1
    gi = sl.in_intervals(sp.t.to_numpy(), gates.t0.to_numpy(), gates.t1.to_numpy())
    sp.loc[gi >= 0, "gate_run"] = gates.run.to_numpy()[gi[gi >= 0]]
    sp_phys = sp[(sp.gate_run >= 0) & sp.hv_on]

    # per-run table
    gem_run = sl.in_intervals(gt, gates.t0.to_numpy(), gates.t1.to_numpy())
    gas_gi = sl.in_intervals(gas.t.to_numpy(), gates.t0.to_numpy(), gates.t1.to_numpy())
    rows = []
    for r in phys.run:
        gidx = np.flatnonzero(gates.run.to_numpy() == r)
        if len(gidx) == 0:
            continue
        m_hv = np.isin(gem_run, gidx)
        m_gas = np.isin(gas_gi, gidx)
        lt = live[m_hv].sum()
        n = int((sp_phys.gate_run == r).sum())
        rows.append(dict(
            run=r, start=jst([phys.loc[phys.run == r, "start"].iloc[0]])[0],
            gate_s=float((gates.t1 - gates.t0).to_numpy()[gidx].sum()), hvon_gate_s=lt, n_spark=n,
            rate_per_h=n / lt * 3600. if lt > 0 else np.nan,
            gem_vset=np.nanmedian(gem.v0set[m_hv]) if m_hv.any() else np.nan,
            gem_vdev_rms=np.nanstd(gem.vmon[m_hv] - gem.v0set[m_hv]) if m_hv.any() else np.nan,
            gem_i_mean=np.nanmean(gem.imon[m_hv]) if m_hv.any() else np.nan,
            gem_i_max=np.nanmax(gem.imon[m_hv]) if m_hv.any() else np.nan,
            o2_mean=gas.o2[m_gas].mean(), h2o_mean=gas.h2o[m_gas].mean(),
            dp_mean=gas.dp[m_gas].mean(), troom_mean=gas.troom[m_gas].mean()))
    tab = pd.DataFrame(rows)
    TAB_DIR.mkdir(parents=True, exist_ok=True)
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    tab.to_csv(TAB_DIR / f"{base}.csv", index=False, float_format="%.4f")

    # summary numbers (inside physics gates)
    gm_gas = gate_mask(gas.t.to_numpy(), gates)
    lines = []
    T = live.sum() / 3600.
    lines.append(f"Runs {r0}-{r1}: {len(phys)} physics runs, gate {((gates.t1 - gates.t0).sum()) / 3600.:.1f} h, "
                 f"of which GEM HV on {T:.1f} h")
    lines.append(f"Sparks (images) in gate & HV on: {len(sp_phys)}  ->  {len(sp_phys) / T:.2f} /h   "
                 f"(all images in window: {len(sp)}, threshold [mV]: "
                 f"{', '.join(str(int(x)) for x in sorted(thr.threshold.dropna().unique()))})")
    lines.append("")
    lines.append(f"{'quantity (in gate)':<28}{'mean':>10}{'std':>9}{'1%':>10}{'99%':>10}{'min':>10}{'max':>10}")
    def addrow(name, x):
        s = stats(x)
        lines.append(f"{name:<28}{s['mean']:>10.3g}{s['std']:>9.3g}{s['p01']:>10.4g}{s['p99']:>10.4g}"
                     f"{s['min']:>10.4g}{s['max']:>10.4g}")
    addrow("O2 [ppm]", gas.o2[gm_gas])
    addrow("H2O [ppm]", gas.h2o[gm_gas])
    addrow("dew point [degC]", gas.td[gm_gas])
    addrow("diff. pressure [Pa]", gas.dp[gm_gas])
    addrow("room temp [degC]", gas.troom[gm_gas])
    for host, name in (("192.168.20.14", "Ar flow in"), ("192.168.20.17", "Ar flow out")):
        f = flow[flow.hostname == host]
        addrow(name, f.fmon[gate_mask(f.t.to_numpy(), gates)])
    for slot, ch, name in HV_CH:
        h = hv[(hv.board_slot == slot) & (hv.channel == ch)]
        m = gate_mask(h.t.to_numpy(), gates)
        addrow(f"{name} VMon-VSet [V]", (h.vmon - h.v0set)[m])
        addrow(f"{name} IMon [uA]", h.imon[m])
    st = hv[gate_mask(hv.t.to_numpy(), gates)].groupby(["board_slot", "channel"]).channel_status.unique()
    lines.append("")
    lines.append("channel_status values seen in gate: "
                 + "; ".join(f"{n}={list(st.get((s, c), []))}" for s, c, n in HV_CH))
    lines.append("O2 reading has 1 ppm steps (values -1/0/1): below the sensor resolution.")
    lines.append(f"per-run table: {TAB_DIR / (base + '.csv')}")

    sl.apply_plot_settings()
    plt.rcParams.update({"font.size": 12, "figure.subplot.left": 0.08, "figure.subplot.right": 0.97,
                         "figure.subplot.bottom": 0.07, "figure.subplot.top": 0.95})
    with PdfPages(IMG_DIR / f"{base}.pdf") as pdf:
        # page 1: summary
        fig = plt.figure(figsize=(11.7, 8.3))
        fig.text(0.03, 0.96, f"HypTPC slow monitor, runs {r0}-{r1}  ({jst([t0])[0]:%Y-%m-%d %H:%M} - "
                 f"{jst([t1])[0]:%m-%d %H:%M} JST)", fontsize=14, va="top")
        fig.text(0.03, 0.90, "\n".join(lines), family="monospace", fontsize=9, va="top")
        pdf.savefig(fig); plt.close(fig)

        # page 2: gas
        fig, ax = plt.subplots(5, 1, figsize=(11.7, 8.3), sharex=True)
        ax[0].plot(jst(gas.t), gas.o2, ".", ms=1); ax[0].set_ylabel("O$_2$ [ppm]")
        ax[1].plot(jst(gas.t), gas.h2o, lw=0.8); ax[1].set_ylabel("H$_2$O [ppm]")
        ax[2].plot(jst(gas.t), gas.dp, lw=0.5); ax[2].set_ylabel("$\\Delta P$ [Pa]")
        for host, lab in (("192.168.20.14", "in"), ("192.168.20.17", "out")):
            f = flow[flow.hostname == host]
            ax[3].plot(jst(f.t), f.fmon, lw=0.8, label=lab)
        ax[3].set_ylabel("Ar flow"); ax[3].legend(fontsize=9, loc="upper right")
        ax[4].plot(jst(gas.t), gas.troom, lw=0.8); ax[4].set_ylabel("room [$^\\circ$C]")
        for a in ax:
            shade(a, gates)
        fmt_time(ax[-1]); ax[0].set_title("Gas (green: physics-run gate)", fontsize=12)
        pdf.savefig(fig); plt.close(fig)

        # page 3/4: HV voltage deviation and current (1-min mean, band = min..max)
        for key, ylab, title in (("dev", "VMon-VSet [V]", "HV voltage stability"),
                                 ("imon", "IMon [$\\mu$A]", "HV current")):
            fig, ax = plt.subplots(len(HV_CH), 1, figsize=(11.7, 8.3), sharex=True)
            for a, (slot, ch, name) in zip(ax, HV_CH):
                h = hv[(hv.board_slot == slot) & (hv.channel == ch)]
                y = (h.vmon - h.v0set).to_numpy() if key == "dev" else h.imon.to_numpy()
                tb, mu, lo, hi = bin_minmax(h.t.to_numpy(), y)
                a.fill_between(jst(tb), lo, hi, color="tab:blue", alpha=0.3, lw=0)
                a.plot(jst(tb), mu, lw=0.6, color="tab:blue")
                if key == "dev":
                    a.set_ylim(-3, 3)
                    vs = h.v0set.to_numpy()
                    for k in np.flatnonzero(np.diff(vs) != 0):
                        a.axvline(jst([h.t.iloc[k + 1]])[0], color="tab:red", lw=0.8)
                a.set_ylabel(name, fontsize=11)
                shade(a, gates)
            fmt_time(ax[-1])
            ax[0].set_title(f"{title}: {ylab}, 1-min mean and min-max band"
                            + (" (red: VSet change; y clipped to +-3 V)" if key == "dev" else ""), fontsize=12)
            pdf.savefig(fig); plt.close(fig)

        # page 5: sparks
        fig, ax = plt.subplots(3, 1, figsize=(11.7, 8.3), sharex=True)
        edges = np.arange(np.floor(t0 / 3600.) * 3600., t1 + 3600., 3600.)
        c_all, _ = np.histogram(sp.t, edges)
        c_on, _ = np.histogram(sp.t[sp.hv_on], edges)
        c_ph, _ = np.histogram(sp_phys.t, edges)
        lt_h, _ = np.histogram(gt, edges, weights=live)
        xc = jst(edges[:-1])
        w = 1. / 24.
        ax[0].bar(xc, c_all, width=w, align="edge", color="0.7", label="all images")
        ax[0].bar(xc, c_on, width=w, align="edge", color="tab:orange", label="GEM HV on")
        ax[0].bar(xc, c_ph, width=w, align="edge", color="tab:red", label="HV on & gate")
        ax[0].set_ylabel("images / h"); ax[0].legend(fontsize=9, loc="upper right")
        with np.errstate(divide="ignore", invalid="ignore"):
            rate = np.where(lt_h > 600., c_ph / lt_h * 3600., np.nan)
            err = np.where(lt_h > 600., np.sqrt(np.maximum(c_ph, 1)) / lt_h * 3600., np.nan)
        ax[1].errorbar(jst(edges[:-1] + 1800.), rate, yerr=err, fmt="o", ms=3, lw=0.8)
        ax[1].set_ylabel("rate in gate [/h]\n(bins with > 10 min live)", fontsize=10)
        ax[2].plot(jst(gt), np.cumsum(live) / 3600., lw=1, label="HV-on gate time [h]")
        ax[2].plot(jst(sp_phys.t), np.arange(1, len(sp_phys) + 1) / 10., lw=1, label="sparks / 10")
        ax[2].legend(fontsize=9, loc="upper left"); ax[2].set_ylabel("cumulative")
        if len(thr):
            a2 = ax[0].twinx(); a2.grid(False)
            a2.plot(jst(thr.t), thr.threshold, "k.", ms=1); a2.set_ylabel("thr [mV]", fontsize=10)
        for a in ax:
            shade(a, gates)
        fmt_time(ax[-1]); ax[0].set_title(f"Spark images (HV on: GEM VMon >= {args.von:.0f} V)", fontsize=12)
        pdf.savefig(fig); plt.close(fig)

        # page 6: per-run view + beam context
        fig, ax = plt.subplots(4, 1, figsize=(11.7, 8.3), sharex=True)
        x = tab.run.to_numpy()
        ok = tab.hvon_gate_s > 300
        ax[0].errorbar(x[ok], tab.rate_per_h[ok], yerr=np.sqrt(np.maximum(tab.n_spark[ok], 1)) / tab.hvon_gate_s[ok] * 3600.,
                       fmt="o", ms=3, lw=0.8)
        ax[0].set_ylabel("spark rate [/h]\n(runs > 5 min)", fontsize=10)
        ax[1].plot(x, tab.gem_i_mean, "o", ms=3); ax[1].set_ylabel("GEM IMon mean [$\\mu$A]", fontsize=10)
        ax[2].plot(x, tab.h2o_mean, "o", ms=3); ax[2].set_ylabel("H$_2$O [ppm]", fontsize=10)
        ax[3].plot(x, tab.dp_mean, "o", ms=3); ax[3].set_ylabel("$\\Delta P$ [Pa]", fontsize=10)
        ax[-1].set_xlabel("run")
        ax[0].set_title("Per physics run (gate-time averages)", fontsize=12)
        pdf.savefig(fig); plt.close(fig)

        fig, ax = plt.subplots(2, 1, figsize=(11.7, 8.3), sharex=True)
        ax[0].plot(jst(acc.t), acc.mr_power, lw=0.5); ax[0].set_ylabel("MR power")
        ax[1].plot(jst(acc.t), acc.sx_splen, ".", ms=1); ax[1].set_ylabel("spill length [s]")
        for a in ax:
            shade(a, gates)
        fmt_time(ax[-1]); ax[0].set_title("Beam (pg-monitor acc)", fontsize=12)
        pdf.savefig(fig); plt.close(fig)

    print("\n".join(lines))
    print(f"wrote {IMG_DIR / (base + '.pdf')}")


if __name__ == "__main__":
    main()
