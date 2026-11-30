"""Certify the geometric reason that each surviving root box fails."""
from collections import Counter
from itertools import combinations,product
import json
from time import perf_counter
from exact import ExactShape
from inspect_points import four_stars,incident
from isolated import BASE,build
from points import dist
from project import chart
from pentagon_ambiguity import sub


def reject(key,reason,audit=False):
    import gram
    f,i,g,j,sign=key
    exact=ExactShape(f,i,g,j,sign)
    geometric=exact.metric_incidence if audit else exact.incidence
    if reason=="closure":
        assert exact.field.zero(exact.r)
        return "tangent or coincident circle centers"
    c,L=next((c,L) for s,c,L in build(tuple(f),i,tuple(g),j) if s==sign)
    if reason=="palette":
        for a,b in combinations(range(6),2):
            if L[a].overlaps(L[b]) and exact.vanishes(sub(exact.L[a],exact.L[b])):
                return "equal core lengths"
        raise ArithmeticError("Could not certify the palette collision.")
    inc=incident(c)
    if inc:
        n,ids=inc
        assert exact.vanishes(geometric([exact.core[k] for k in ids]))
        return f"core incidence {n}"
    options={}
    starlist=gram.stars(c,L) if audit else four_stars(c,L)
    for (s,r),q in starlist.items():
        missing=next(k for k in range(5) if k not in s)
        if audit:
            t=(0,2,1,3)
            qp=chart.MetricCurvePlane.placement(exact,exact.core,exact.L,tuple(s[k] for k in t),tuple(r[k] for k in t))
        else:
            qp=exact.placement(exact.core,exact.L,s,r)
        m=dist(q,c[missing])
        if any(m.overlaps(v) and exact.vanishes(exact.spoke(qp,exact.core[missing],h)) for h,v in enumerate(L)):
            continue
        inc=incident((*c,q))
        if inc:
            n,ids=inc
            pts=exact.core+[qp]
            assert exact.vanishes(geometric([pts[k] for k in ids]))
            continue
        options.setdefault(missing,[]).append((q,qp,r))
    if len(options)<4:
        return f"{len(options)} possible missed vertices"
    for roles in combinations(options,4):
        for selected in product(*(options[k] for k in roles)):
            pts=(*c,*(v[0] for v in selected))
            inc=incident(pts)
            if inc:
                n,ids=inc
                alg=exact.core+[v[1] for v in selected]
                assert exact.vanishes(geometric([alg[k] for k in ids]))
            else:
                return "joint survivor"
    return "joint incidence"


def run(filename="isolated-remainder.json",limit=None):
    data=json.loads((BASE/filename).read_text())
    counts=Counter()
    survivors=[]
    start=perf_counter()
    for k,(key,reason) in enumerate(data[:limit],1):
        try:
            outcome=reject(key,reason,filename.startswith("audit-"))
        except Exception:
            print("Failed on",k,key,reason,flush=True)
            raise
        counts[outcome]+=1
        if outcome=="joint survivor":
            survivors.append(key)
        if k%100==0:
            print(k,dict(counts),"sec",round(perf_counter()-start,1),flush=True)
    print("Exact",len(data[:limit]),dict(counts),"sec",round(perf_counter()-start,1),flush=True)
    print("Survivors",survivors)
    assert not survivors and not counts.get("joint incidence"), "Four individual missed roles remain."
    return survivors


if __name__=="__main__":
    import sys
    run(*sys.argv[1:])
