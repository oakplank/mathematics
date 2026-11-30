"""Find the geometric obstruction in candidate core boxes."""
from collections import Counter
from itertools import combinations, product
import json

from isolated import BASE,build
from points import cross, dist, norm, sub, SUPPORTS, ROWS


def area(a,b,c):
    return cross(sub(b,a),sub(c,a))


def circle(a,b,c,d):
    x,y,z=(sub(v,d) for v in (a,b,c))
    return norm(x)*cross(y,z)+norm(y)*cross(z,x)+norm(z)*cross(x,y)


def incident(pts):
    for k,op in ((3,area),(4,circle)):
        for group in combinations(range(len(pts)),k):
            if op(*(pts[i] for i in group)).contains(0):
                return k,group
    return None


def four_stars(core,L):
    out = {}
    for s in SUPPORTS:
        i,j,k,l=s
        u,v=(sub(core[t],core[i]) for t in (j,k))
        den=2*cross(u,v)
        assert not den.contains(0)
        ru,rv=norm(u),norm(v)
        for a,b,c in product(range(6),repeat=3):
            h,g=ru+L[a]-L[b],rv+L[a]-L[c]
            x,y=(h*v[1]-g*u[1])/den,(g*u[0]-h*v[0])/den
            if not (x*x+y*y).overlaps(L[a]):
                continue
            q=x+core[i][0],y+core[i][1]
            w=dist(q,core[l])
            for d in range(6):
                r=(a,b,c,d)
                if w.overlaps(L[d]) and r in ROWS[s]:
                    out[s,r]=q
    return out


def inspect():
    raw=json.loads((BASE/"isolated-remainder.json").read_text())
    counts=Counter()
    survivors=[]
    for (f,i,g,j,sgn),reason in raw:
        if reason!="sites":
            continue
        c,L=next((c,L) for s,c,L in build(tuple(f),i,tuple(g),j) if s==sgn)
        incidence=incident(c)
        if incidence:
            counts[f"core incidence {incidence[0]}"]+=1
            continue
        stars=four_stars(c,L)
        good={s for (s,r),q in stars.items() if not incident((*c,q))}
        counts[f"individually admissible supports {len(good)}"]+=1
        if len(good)>=4:
            survivors.append((f,i,g,j,sgn,len(stars),len(good)))
    print(counts,"survivors",len(survivors))
    print(survivors[:4])


if __name__=="__main__":
    inspect()
