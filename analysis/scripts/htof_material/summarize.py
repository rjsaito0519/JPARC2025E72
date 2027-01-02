"""Keep the first pass and the saved-state diagnostic distinct."""
import csv
from math import hypot, isclose
from statistics import median
from replay import CASE, R, read, key, rejected
from audit import audit
from material import expected, residual_shift


def summarize():
    with (CASE/"tags.tsv").open() as f:
        keys=[tuple(int(r[k]) for k in ("run","event","entry","index","track"))+
              ((2212 if r["group"]=="proton" else -211),) for r in csv.DictReader(f,delimiter="\t")]
    rows=read("")
    assert [key(r) for r in rows]==keys and len(keys)==16
    with (R/"probes.csv").open() as f:
        probes=audit(f,keys)
    with (CASE/"replay/grid.csv").open() as f:
        grid=list(csv.DictReader(f))
    endpoints={i: (float(L),hypot(*map(float,tail[-3:]))) for i,pdg,L,*tail in rejected()}
    results=[]
    for r in rows:
        k=key(r)
        p=probes[k]
        i=r["candidate_index"]
        res=dict(index=i,pdg=k[-1],fit=r["fit_status_name"],stage=r["stage_reason"],
                 original=p["status"],common=False)
        results.append(res)
        if p["status"]=="unselected":
            continue
        if p["status"]=="sampled":
            points,L,native=p["points"],p["length_cm"],p["native_ns"]
            assert (p["plane"],p["segment"],p["cluster"])==tuple(int(r["diagnostic_"+s]) for s in ("plane","segment","cluster_index"))
        else:
            L,end=endpoints[i]
            for jac in ("1","0"):
                g=[a for a in grid if a["id"]==i and a["jac"]==jac]
                assert [int(a["i"]) for a in g]==list(range(33))
                err=max(abs(float(a["error_cm"])) for a in g)
                if jac=="1":
                    res["max_jac_error_mm"]=10*err
                    continue
                assert err<.001 and float(g[-1]["gap_mm"])<.2 and float(g[-1]["dp_gev"])<1e-5
                res["replay_gap_mm"]=float(g[-1]["gap_mm"])
                points=[(float(a["s_cm"]),float(a["p_gev"])) for a in g[:-1]]+[(L,end)]
                native=float(g[-1]["native_ns"])
        assert isclose(points[0][1],float(r["p_vtx_GeV_c"]),abs_tol=1e-9)
        assert isclose(L*10,float(r["diagnostic_L_sec_mm"]),abs_tol=1e-8)
        t=expected(points,k[-1],L,32)
        res.update(tof32_ns=t,d32_16_ps=1000*(t-expected(points[::2],k[-1],L,16)),
                   d32_native_ps=1000*(t-native))
        if (r["coherent_htof_success_v5"]=="1" and r["helix_tof_valid"]=="1"
            and all(r["diagnostic_"+s]==r["helix_"+s] for s in ("cluster_index","plane","segment"))
            and abs(float(r["diagnostic_t_sec_ns"])-float(r["helix_t_sec_ns"]))<1e-8):
            diff=residual_shift(points,k[-1],L,32,float(r["helix_L_sec_mm"])/10,float(r["helix_p_vtx_GeV_c"]))
            assert abs(diff["total"]-diff["length"]-diff["momentum_combined"]-diff["transport"])<1e-10
            res.update(common=True,**{s+"_ps":1000*diff[s] for s in ("length","momentum_combined","transport","total")})
        print(i,*(round(res.get(s,0),4) for s in ("d32_16_ps","d32_native_ps","transport_ps","total_ps")),res["common"])
    return results


if __name__=="__main__":
    results=summarize()
    for pdg in (2212,-211):
        group=[r for r in results if r["pdg"]==pdg]
        print(pdg,"fit,grid,common",sum(r["fit"]=="fit_success" for r in group),
              sum("tof32_ns" in r for r in group),sum(r["common"] for r in group))
        for s in ("length_ps","momentum_combined_ps","transport_ps","total_ps","d32_16_ps","d32_native_ps"):
            v=[r[s] for r in group if s in r]
            print(s,"median",round(median(v),4),"max abs",round(max(map(abs,v)),4))
    with (CASE/"summary.csv").open("x") as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in results for k in r)))
        w.writeheader()
        w.writerows(results)
