"""All real parameters and all exterior pairs for the four viable conics."""
from collections import Counter, defaultdict
from itertools import combinations, product
import sys
from core import EDGES, HERE, WORDS, extract, square

sys.path.insert(0,str(HERE.parent / "six-distance-cores"))
from curves import (ONE, T, ZERO, Poly, all_distances, at_factor, core_inc,
                    equality_factors, factors, fits, hkey, inc_for_star, spokes)
from families import add_rhs, difference, meet, pair_frame


def chart(i):
    C,L,F,P,bad = extract(WORDS[i])
    assert not bad
    if i in (0,1):
        w = T*T-T+1
        x,y = 3*ONE,w+3*T
    elif i == 3:
        w = 3*ONE
        x,y = T*T+T+1,(T-1)**2
    elif i == 4:
        w = T*T-5*T+13
        x,y = w+3*T-9,w+T*(3*T-9)
    else:
        raise ValueError(i)
    def hom(f,n):
        return sum((c*x**a*y**b*w**(n-a-b) for (a,b),c in f.to_dict().items()),ZERO)
    assert not hom(F,2)
    points = [(hom(a,1),hom(b,1)) for a,b in P]
    lengths = [w*hom(z,1) for z in L]
    assert all(square(points[a],points[b]) == lengths[int(c)-1]
               for (a,b),c in zip(EDGES,WORDS[i]))
    return points,lengths


def cover(P):
    # Pick triples until each possible set of five old spokes contains one.
    uncovered = set(combinations(range(8),5))
    options = {t:{s for s in uncovered if set(t)<=set(s)} for t in combinations(range(8),3)}
    chosen = []
    while uncovered:
        t = max(options, key=lambda t:len(options[t] & uncovered))
        chosen.append(t)
        uncovered -= options[t]
    return chosen


def singles(P,L):
    base = all_distances(P)
    defects = list(core_inc(P,L))
    assert all(defects)
    banned = {h for d in defects for h in factors(d)}
    special = defaultdict(dict)
    generic = {}
    triples = cover(P)
    for i,j,k in triples:
        a,b = difference(P[i],P[j]),difference(P[i],P[k])
        for r,s,t in product(L,repeat=3):
            p = meet(add_rhs(a,r-s),add_rhs(b,r-t))
            assert p is not None
            S = spokes(p,P)
            if not all(S):
                continue
            w = p[2]**2
            full = [w*d for d in base]+S
            g = S[i]-w*r
            key = tuple(map(hkey,p))
            if not g and fits(full):
                if all(inc_for_star(p,P)):
                    generic[key] = p
                continue
            events = set(factors(g)) if g else equality_factors(full)
            for h in events-banned:
                f = Poly(list(h))
                if p[2]%f and fits([z%f for z in full]) and all(z%f for z in inc_for_star(p,P)):
                    special[h][key] = p
    return list(generic.values()),special,banned


def valid_pairs(P, candidates, f):
    unique = {tuple(map(hkey,p)):p for p in candidates if p is not None}
    pool = []
    for p in unique.values():
        a = [s%f for s in all_distances([*P,p])]
        if fits(a) and all(v%f for v in inc_for_star((*p,ONE),P)):
            pool.append(p)
    hits = []
    for p,q in combinations(pool,2):
        pts = [*P,p,q]
        vals = [v%f for v in all_distances(pts)]
        if fits(vals) and all(v%f for v in core_inc(pts,[])):
            assert sorted(Counter(map(hkey,vals)).values()) == list(range(1,10))
            hits.append((p,q))
    return pool,hits


def solve(i,audit=False):
    P,L = chart(i)
    generic,special,banned = singles(P,L)
    events = set(special)
    for p,q in combinations(generic,2):
        pts = pair_frame(P,p,q)
        if not all(core_inc(pts,[])):
            continue
        full = all_distances(pts)
        assert not fits(full), ("generic completion",i,p,q)
        events.update(equality_factors(full)-banned)
    totals = 0
    factor_table = []
    relevant = []
    for h in sorted(events,key=lambda h:(len(h),h)):
        f = Poly(list(h))
        fixed = [(x%f,y%f) for x,y in P]
        assert all(v%f for v in core_inc(fixed,[s%f for s in L]))
        pool,hits = valid_pairs(fixed,[at_factor(p,f) for p in [*generic,*special[h].values()]],f)
        assert not hits,(i,f,hits)
        totals += len(pool)
        from rigid import positive_embeddings
        factor_table.append((str(f),positive_embeddings(f,ONE),len(pool)))
        if {tuple(map(hkey,p)) for p in pool} - {
                tuple(map(hkey,pt)) for p in generic if (pt:=at_factor(p,f))}:
            relevant.append(str(f))
        if audit:
            from marked_eight import completions
            from rigid import Plane
            stars,pairs = completions(Plane((ONE,ONE/2,ONE),f),list(reversed(fixed)),True)
            assert {tuple(map(hkey,p)) for p in pool} == stars and not pairs,(i,f)
    if audit:
        from marked_eight import completions
        from rigid import Plane
        for n,d in [(29,13),(-19,8)]:
            f = Poly([-n,d])
            assert all(v%f for v in core_inc(P,L)) and hkey(f/f.leading_coefficient()) not in events
            stars,pairs = completions(Plane((ONE,ONE/2,ONE),f),[(x%f,y%f) for x,y in P],True)
            assert stars == {tuple(map(hkey,at_factor(p,f))) for p in generic} and not pairs
    print("Conic",i,"triple cover",len(cover(P)),"generic exterior points",len(generic),
          "event factors",len(events),"stars summed across factors",totals,
          "factors with extra stars",len(relevant),"ten-point completions 0",
          "chord audit",audit,flush=True)
    if audit:
        print("  Generic rational points (x,y,w) in the scaled chart:",[tuple(map(str,p)) for p in generic])
        print("  Events (irreducible, real roots, eligible points):",factor_table,flush=True)
    return len(generic),len(events),totals


if __name__ == "__main__":
    for i in [int(a) for a in sys.argv[1:] if not a.startswith("--")] or [0,1,3,4]:
        solve(i,"--audit" in sys.argv)
