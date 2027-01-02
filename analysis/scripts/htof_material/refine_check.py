import csv
from math import hypot
from material import expected
from replay import CASE, rejected


def check():
    record, = [r for r in rejected() if r[0]=="8"]
    L=float(record[2])
    nodes={}
    for directory, stride in (("replay",4),("refinement",1)):
        with (CASE/directory/"grid.csv").open() as f:
            for r in csv.DictReader(f):
                if r["id"]!="8" or r["jac"]!="0":
                    continue
                i=int(r["i"])*stride
                assert i not in nodes
                nodes[i]=float(r["s_cm"]),float(r["p_gev"])
                if i==128:
                    native=float(r["native_ns"])
    assert len(nodes)==129
    nodes[128]=(L,hypot(*map(float,record[-3:])))
    times={n:expected([nodes[i] for i in range(0,129,128//n)],2212,L,n) for n in (16,32,64,128)}
    print(times,"native",native,"p(0),p(L)",nodes[0][1],nodes[128][1])
    print("ps differences",[(times[n]-times[n//2])*1000 for n in (32,64,128)])
    print("largest changes",sorted((abs(nodes[i][1]-nodes[i-1][1]),i) for i in range(1,129))[-4:])


if __name__=="__main__":
    check()
