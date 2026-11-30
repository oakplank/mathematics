"""Interval sieve for the isolated part of a four-spoke projection."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
from time import perf_counter

from points import locate, palette, roots, shapes, usable_masks
from project import BASE, CENTERS


def rational_square(f):
    return len(f)==2 or len(f)==3 and f[1]==0


@lru_cache(maxsize=35000)
def build(f,i,g,j):
    a,b = roots(f)[i],roots(g)[j]
    return tuple((s,c,None if c is None else palette(c)) for s,c in shapes(a,b))


def run(rational=False,switch=False,audit=False):
    import gram
    prefix="audit-" if audit else ""
    if switch:
        _,rows=json.loads((BASE/(prefix+"curves.json")).read_text())
    else:
        rows=json.loads((BASE/(prefix+"projection.json")).read_text())
    counts = Counter()
    unresolved = {}
    tested = {}
    seeds = []
    start = perf_counter()
    for row_idx,(r,curves,aa,bb) in enumerate(rows,1):
        for f in map(tuple,aa):
            if f in ((0,1),(-3,0,1)) or rational and not rational_square(f):
                continue
            for g in map(tuple,bb):
                if g in ((0,1),(-1,0,3)) or rational and not rational_square(g):
                    continue
                for i,a in enumerate(roots(f)):
                    if (a>0 if audit else a<0):
                        continue
                    for j,b in enumerate(roots(g)):
                        key = (f,i,g,j)
                        counts["boxes"]+=1
                        for sign,c,L in build(*key):
                            sk = (*key,sign)
                            if sk in tested:
                                continue
                            if c is None:
                                unresolved[sk]="closure"
                                tested[sk]=True
                                continue
                            residual=gram.Triangle(c,CENTERS).residual(L,r) if audit else locate(c,CENTERS,L,r)
                            if any(not v.contains(0) for v in residual):
                                continue
                            counts["seed"]+=1
                            seeds.append(sk)
                            if any(x.overlaps(y) for x,y in combinations(L,2)):
                                outcome="palette"
                            else:
                                m = gram.masks(c,L) if audit else usable_masks(c,L)
                                counts[f"supports {len(m)}"]+=1
                                outcome="sites" if len(m)>=4 else None
                            if outcome:
                                unresolved[sk]=outcome
                            tested[sk]=True
        if row_idx%200==0:
            print("Rows",row_idx,dict(counts),"unresolved",len(unresolved),
                  "seconds",round(perf_counter()-start,1),flush=True)
    tag=prefix+("rational-" if rational else "")+("switch-" if switch else "")
    (BASE/(tag+"isolated-remainder.json")).write_text(json.dumps([[k,v] for k,v in unresolved.items()],separators=(",",":")))
    if not rational and not switch:
        (BASE/(prefix+"seeds.json")).write_text(json.dumps(seeds,separators=(",",":")))
    print("Final",dict(counts),"unresolved",Counter(unresolved.values()),
          "seconds",round(perf_counter()-start,1),flush=True)


if __name__=="__main__":
    import sys
    run("--rational" in sys.argv,"--switch" in sys.argv,"--audit" in sys.argv)
