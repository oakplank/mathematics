"""Exhaust the points belonging to moving four-spoke curves in four roles."""
from collections import Counter
from itertools import combinations
import json
from flint import arb
from curves import from_key
from isolated import BASE,build
from points import roots,usable_masks
from project import projections


def value(key,a,b):
    return sum((c*a**i*b**j for (i,j),c in key),arb(0))


def run(audit=False):
    import gram
    tag="audit-" if audit else ""
    required=0 if audit else 3
    records,_=json.loads((BASE/(tag+"curves.json")).read_text())
    assert max(len(s) for k,s in records)<4
    assert all(from_key(k).gcd(from_key(l)).total_degree()==0
               for (k,_),(l,_) in combinations(records,2))
    out={}
    stats=Counter()
    seen=set()
    for (k1,s1),(k2,s2) in combinations(records,2):
        if required not in s1+s2:
            continue
        f,g=from_key(k1),from_key(k2)
        aa,bb=projections([f,g],1),projections([f,g],0)
        stats["intersections"]+=1
        for F in map(tuple,aa):
            if F in ((0,1),(-3,0,1)):
                continue
            for G in map(tuple,bb):
                if G in ((0,1),(-1,0,3)):
                    continue
                for i,a in enumerate(roots(F)):
                    if (a>0 if audit else a<0):
                        continue
                    for j,b in enumerate(roots(G)):
                        k=(F,i,G,j)
                        if k in seen:
                            continue
                        seen.add(k)
                        roles={v for expr,ss in records if value(expr,a,b).contains(0) for v in ss}
                        if required not in roles or len(roles)<4:
                            continue
                        stats["four moving roles"]+=1
                        for s,c,L in build(*k):
                            z=(*k,s)
                            if c is None:
                                out[z]="closure"
                            elif any(x.overlaps(y) for x,y in combinations(L,2)):
                                out[z]="palette"
                            elif len(gram.masks(c,L) if audit else usable_masks(c,L))>=4:
                                out[z]="sites"
                            else:
                                stats["fewer than four actual roles"]+=1
    (BASE/(tag+"curve-isolated-remainder.json")).write_text(json.dumps(list(out.items()),separators=(",",":")))
    print(dict(stats),"distinct root boxes",len(seen),"remaining",Counter(out.values()))


if __name__=="__main__":
    import sys
    run("--audit" in sys.argv)
