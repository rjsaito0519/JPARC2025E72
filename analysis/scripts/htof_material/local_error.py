"""Local trapezoid changes on the retained 128-step path. No propagation."""
import csv
from math import hypot, fsum
from replay import CASE
from material import MASS, C, expected


def check():
    nodes={}
    for directory,stride in (("regression",4),("refinement",1)):
        file="points.csv" if stride==4 else "grid.csv"
        with (CASE/directory/file).open() as stream:
            rows=csv.reader(stream)
            if stride==1:
                next(rows)
            for r in rows:
                if stride==4 and r[3]!="8":
                    continue
                if stride==1 and (r[0]!="8" or r[1]!="0"):
                    raise ValueError("unexpected refined tag")
                index,s,p=r[11:14] if stride==4 else r[2:5]
                i=stride*int(index)
                assert i not in nodes
                nodes[i]=(float(s),float(p))
    assert set(nodes)==set(range(129))
    def time(i,j):
        a,p=nodes[i]
        b,q=nodes[j]
        return (b-a)*(hypot(1,MASS[2212]/p)+hypot(1,MASS[2212]/q))/(2*C)*1000
    def pieces(stride):
        return [fsum(time(j,j+stride) for j in range(i,i+4,stride)) for i in range(0,128,4)]
    raw,mid,fine=map(pieces,(4,2,1))
    assert abs(sum(fine)-1000*expected([nodes[i] for i in range(129)],2212,nodes[128][0],128))<1e-8
    print("T32-T128 ps",sum(raw)-sum(fine),"last interval ps",raw[-1]-fine[-1],
          "remaining signed ps",sum(raw[:-1])-sum(fine[:-1]))
    for label,a,b in (("32->64",raw,mid),("64->128",mid,fine)):
        delta=[y-x for x,y in zip(a,b)]
        ranks=sorted(range(32),key=lambda i:-abs(delta[i]))
        print(label,"sum abs ps",sum(map(abs,delta)),"top (zero-based interval, ps)",
              [(i,delta[i]) for i in ranks[:4]])
    for i in (0,31):
        print(i,"s [cm]",nodes[i*4][0],nodes[i*4+4][0],"p drop MeV/c",
              1000*(nodes[i*4][1]-nodes[i*4+4][1]))


if __name__=="__main__":
    check()
