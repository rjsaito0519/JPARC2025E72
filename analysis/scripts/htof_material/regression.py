"""Check the real sampler with serialized states only, no ROOT trees or fitting."""
import csv
import math
import sys
from pathlib import Path
from replay import CASE, R, read, audit, key

OUT=CASE/"regression"
HERE=Path(__file__).resolve().parent


def prepare():
    OUT.mkdir()
    rows=read("")
    directions=read(".directions.csv")
    with (R/"probes.csv").open() as f:
        original=audit(f,[key(r) for r in rows])
    with (OUT/"states.txt").open("x") as stream:
        for r,v in zip(rows,read(".propagation.csv"),strict=True):
            if original[key(r)]["status"]=="unselected":
                continue
            assert all(r[k]==v[k] for k in ("run","event","entry","candidate_index","track"))
            c,=[a for a in directions if a["event"]==r["event"] and a["i_kcand"]==r["track"]
                and a["plane"]==r["diagnostic_plane"] and a["direction"]=="1"
                and a["segment"]==r["diagnostic_segment"] and a["status"]=="crossing_found"]
            print(*(r[k] for k in ("run","event","entry","track","diagnostic_cluster_index",
                                    "diagnostic_plane","diagnostic_segment","candidate_index","pdg")),
                  c["path_cm"],*(v["vertex_state_"+k+"_tpc_mm"] for k in "xyz"),
                  *(v["vertex_state_mom_"+k+"_genfit_GeV_c"] for k in "xyz"),
                  *(c[k+"_tpc_mm"] for k in "xyz"),*(c["mom_"+k+"_GeV_c"] for k in "xyz"),file=stream)
    src=CASE/"replay"
    prefix=(src/"replay.cc").read_text().split('  std::ifstream in("states.txt");')[0]
    assert "processTrack" not in prefix
    (OUT/"regression.cc").write_text(prefix+(HERE/"Regression.inc").read_text())
    (OUT/"CMakeLists.txt").write_text((src/"CMakeLists.txt").read_text().replace("replay","regression"))


def verify():
    with (CASE/"summary.csv").open() as f:
        summary={int(r["index"]):r for r in csv.DictReader(f)}
    keys=[key(r) for r in read("") if summary[int(r["candidate_index"])]["original"]!="unselected"]
    with (OUT/"points.csv").open() as f:
        data=audit(f,keys)
    with (CASE/"replay/grid.csv").open() as f:
        grid={(int(r["id"]),int(r["i"])):r for r in csv.DictReader(f) if r["jac"]=="0"}
    assert len(data)==10
    err=[]
    for k,v in data.items():
        i=k[3]
        row=summary[i]
        assert v["status"]=="sampled" and v["native_ns"] is None
        dt=1000*(v["tof32_ns"]-float(row["tof32_ns"]))
        if row["original"]=="probe_invalid":
            for j,(s,p) in enumerate(v["points"][:-1]):
                ref=grid[i,j]
                err.append((abs(s-float(ref["s_cm"])),abs(p-float(ref["p_gev"]))))
            assert abs(dt)<1e-6
        print(i,row["original"],"change_ps",dt)
    assert len(err)==256
    print("max errors (cm,GeV/c)",*[max(x) for x in zip(*err)])
    assert max(max(x) for x in err)<1e-9


if __name__=="__main__":
    if sys.argv[1:]==["prepare"]:
        prepare()
    else:
        verify()
