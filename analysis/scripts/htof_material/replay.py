"""Repropagate eight rejected grids from saved vertex states, without track fitting."""
import csv
from select_pairs import CASE
from audit import audit

R = CASE/"result"


def read(suffix):
    with (R/("transport.csv"+suffix)).open() as f:
        return list(csv.DictReader(f))


def key(r):
    return tuple(int(r[k]) for k in ("run","event","entry","candidate_index","track","pdg"))


def rejected():
    rows = read("")
    with (R/"probes.csv").open() as f:
        data = audit(f, [key(r) for r in rows])
    for r,v in zip(rows,read(".propagation.csv"),strict=True):
        if data[key(r)]["status"] != "probe_invalid":
            continue
        assert all(r[k]==v[k] for k in ("run","event","entry","candidate_index","track"))
        c, = [a for a in read(".directions.csv") if a["event"]==r["event"]
              and a["plane"]==r["diagnostic_plane"] and a["direction"]=="1"
              and a["segment"]==r["diagnostic_segment"] and a["status"]=="crossing_found"]
        yield [r["candidate_index"],r["pdg"],c["path_cm"],
               *(v["vertex_state_"+k+"_tpc_mm"] for k in "xyz"),
               *(v["vertex_state_mom_"+k+"_genfit_GeV_c"] for k in "xyz"),
               *(c[k+"_tpc_mm"] for k in "xyz"),*(c["mom_"+k+"_GeV_c"] for k in "xyz")]


if __name__=="__main__":
    out=CASE/"replay"
    out.mkdir()
    records=list(rejected())
    assert len(records)==8
    with (out/"states.txt").open("x") as f:
        for row in records:
            print(*row,file=f)
    src=(CASE/"transport.cc").read_text()
    body=src[:src.index('#include "BeamRunCondition.hh"')]
    body+=src[src.index("bool LoadMaterialGeometry"):src.index("FitData FitOneTrack")]
    body+="\nint main(int argc,char** argv){if(argc!=3)return 2;std::string gdml_path=argv[1],field_path=argv[2];constexpr double kCenterTesla=1.01487811094646;\n"
    body+=src[src.index("  if(!LoadMaterialGeometry"):src.index("  genfit::KalmanFitterRefTrack fitter;")]
    body+=(__import__("pathlib").Path(__file__).with_name("Replay.inc")).read_text()
    assert "processTrack" not in body
    (out/"replay.cc").write_text(body)
    (out/"CMakeLists.txt").write_text((CASE/"CMakeLists.txt").read_text().replace("transport","replay"))
