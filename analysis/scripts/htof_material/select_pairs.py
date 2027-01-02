"""Independent kinematic tags. Read only pair geometry and tracking metadata."""
import csv
from hashlib import sha256
from math import hypot, sqrt, isfinite
from pathlib import Path
from pilot_keys import EXCLUDE
from check_driver import HERE
import uproot

CASE = HERE.parents[2]/".work/htof_pair_transport_v1"
TPC = Path("/group/had/sks/Users/sryuta/tmp/kpsc_xsec/kpsc_genfit_track_input_20261216/full3774/root_helix/run03774_TPCHelix.root")
BRANCHES = ("run_number event_number charge is_beam is_accidental closeDistTpc "
            "vtxTpc vtyTpc vtzTpc mom_vtx mom_vty mom_vtz pair_is_k18").split()


def tags(e):
    pos, neg = [], []
    for i, q in enumerate(e["charge"]):
        if e["is_beam"][i] or e["is_accidental"][i]:
            continue
        if q == 1:
            pos.append(i)
        elif q == -1:
            neg.append(i)
    for i in pos:
        for j in neg:
            d = e["closeDistTpc"][i][j]
            if not 0 <= d < 5 or any(e["pair_is_k18"][u][v] != 0 for u,v in ((i,j),(j,i))):
                continue
            x,y,z = [e[k][i][j] for k in ("vtxTpc","vtyTpc","vtzTpc")]
            if not (hypot(x,z+143) < 60 and abs(y) < 60):
                continue
            p, pi = [[e["mom_vt"+k][u][v] for k in "xyz"] for u,v in ((i,j),(j,i))]
            if not all(map(isfinite, p+pi)):
                continue
            energy = hypot(.9382720813,*p)+hypot(.13957039,*pi)
            mass = sqrt(energy**2-sum((a+b)**2 for a,b in zip(p,pi)))
            if abs(mass-1.115683) <= .008:
                yield i,j,mass,d,x,y,z


def select():
    excluded = set()
    for path in EXCLUDE:
        with path.open() as f:
            for r in csv.DictReader(f, delimiter="\t" if path.suffix==".tsv" else ","):
                excluded.add((int(r["run"]),int(r["event"])))
    result = []
    with uproot.open(TPC) as f:
        tree = f["tpc"]
        for start in range(0,8192,512):
            block = tree.arrays(BRANCHES, entry_start=start, entry_stop=start+512).to_list()
            for n,e in enumerate(block,start):
                key = e["run_number"], e["event_number"]
                if key[0]!=3774 or key in excluded:
                    continue
                pairs = list(tags(e))
                if len(pairs)!=1:
                    continue
                i,j,m,d,x,y,z = pairs[0]
                pion = len(result)%2
                track,partner = (j,i) if pion else (i,j)
                result.append(("pi_minus" if pion else "proton",*key,n,len(result),track,partner,m,d,x,y,z))
                excluded.add(key)
                if len(result)==16:
                    return result
    return result


if __name__ == "__main__":
    rows = select()
    if not rows:
        raise ValueError("no independent pairs")
    path = CASE/"tags.tsv"
    with path.open("x") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow("group run event entry index track partner mass_GeV dca_mm x_mm y_mm z_mm".split())
        writer.writerows(rows)
    print(len(rows), "tags up to entry", rows[-1][3], sha256(path.read_bytes()).hexdigest())
