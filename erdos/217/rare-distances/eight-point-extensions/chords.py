"""Independent one-parameter check using signed chord heights and all coincidences."""
from collections import Counter, defaultdict
from itertools import combinations, product
from core import PALASTI, norm, square, sub
from conics import (ONE, ZERO, Poly, all_distances, at_factor, chart, core_inc,
                    factors, hkey, inc_for_star, pair_frame, singles)


def dot2(a,b):
    return a[0]*(2*b[0]+b[1])+a[1]*(b[0]+2*b[1])


def canonical(x,y,w):
    g = x.gcd(y).gcd(w)
    d = w.leading_coefficient()/g.leading_coefficient()
    return tuple((v//g)/d for v in (x,y,w))


def candidates(P,L):
    for a,b in combinations(range(5),2):
        d = sub(P[b],P[a])
        normal = -d[0]-2*d[1],2*d[0]+d[1]
        D = norm(d)
        assert norm(normal)==3*D and not dot2(d,normal)
        delta = [sub(P[a],p) for p in P]
        h = [dot2(q,normal) for q in delta]
        for r,s in product(L,repeat=2):
            A = D+r-s
            disc = 4*D*r-A*A
            offset = [2*D*(r+norm(q))+A*dot2(q,d) for q in delta]
            for j in [i for i in reversed(range(len(P))) if i not in (a,b)][:4]:
                den = h[j]
                assert den
                for t in L:
                    num = 2*D*t-offset[j]
                    # The centers a,b,j are noncollinear, so the signed height is defined.
                    eq = 3*num*num-disc*den*den
                    w = 2*D*den
                    p = (w*P[a][0]+A*den*d[0]+num*normal[0],
                         w*P[a][1]+A*den*d[1]+num*normal[1],w)
                    yield p,eq,[den*g+num*m for g,m in zip(offset,h)]


def fits(ds,cap):
    cnt = sorted(Counter(map(hkey,ds)).values(),reverse=True)
    return all(ds) and len(cnt)<=cap and all(v<=cap-i for i,v in enumerate(cnt))


def collisions(values):
    distinct = list({hkey(v):v for v in values}.values())
    return {f for a,b in combinations(distinct,2) for f in factors(a-b)}


def classify(P,L,cap):
    base = all_distances(P)
    banned = {h for p in core_inc(P,L) for h in factors(p)}
    generic,special = {},defaultdict(set)
    for p,eq,star in candidates(P,L):
        if not all(star):
            continue
        full = [p[2]*d for d in base]+star
        if not eq and fits(full,cap):
            if all(inc_for_star(p,P)):
                q = canonical(*p)
                generic[tuple(map(hkey,q))] = q
            continue
        trials = set(factors(eq)) if eq else collisions(full)
        for h in trials-banned:
            f = Poly(list(h))
            if p[2]%f and fits([d%f for d in full],cap):
                if all(v%f for v in inc_for_star(p,P)):
                    q = at_factor(p,f)
                    special[h].add(tuple(map(hkey,q)))
    return generic,special


def pair_check(P,points,f,cap):
    for p,q in combinations(points,2):
        group = [*P,p,q]
        if fits([v%f for v in all_distances(group)],cap) and all(v%f for v in core_inc(group,[])):
            yield p,q


def audit_conic(i):
    P,L = chart(i)
    generic,special = classify(P,L,9)
    direct,events,banned = singles(P,L)
    assert set(generic)=={tuple(map(hkey,p)) for p in direct}
    tests = set(special)|set(events)
    for p,q in combinations(generic.values(),2):
        group = pair_frame(P,p,q)
        if all(core_inc(group,[])):
            assert not fits(all_distances(group),9)
            tests |= collisions(all_distances(group))-banned
    for h in tests:
        f = Poly(list(h))
        fixed = [(x%f,y%f) for x,y in P]
        common = {tuple(map(hkey,at_factor(p,f))) for p in direct}
        extra_a = special[h]-common
        extra_b = {tuple(map(hkey,at_factor(p,f))) for p in events[h].values()}-common
        assert extra_a==extra_b,(i,f)
        points = [tuple(Poly(list(x)) for x in pt) for pt in common|extra_a]
        assert not list(pair_check(fixed,points,f,9)),(i,f)
    print("Symbolic chord audit",i,"common generic and exceptional pools; full pair tests at",
          len(tests),"irreducible factors",flush=True)


def positive():
    full = [(Poly([y-x]),Poly([2*x])) for x,y in PALASTI]
    assert sorted(Counter(map(hkey,all_distances(full))).values()) == list(range(1,8))
    assert all(core_inc(full,[]))
    verified = 0
    for ids in combinations(range(8),6):
        P = [full[i] for i in ids]
        L = list({hkey(d):d for d in all_distances(P)}.values())
        if len(L)!=6:
            continue
        generic,special = classify(P,L,7)
        assert not special
        missing = {tuple(map(hkey,p)) for i,p in enumerate(full) if i not in ids}
        candidates = [at_factor(p,Poly([0,1])) for p in generic.values()]
        assert any({tuple(map(hkey,p)),tuple(map(hkey,q))}==missing for p,q in
                   pair_check(P,candidates,Poly([0,1]),7))
        verified+=1
    assert verified
    print("Palasti true eight-point completion recovered on all",verified,
          "six-vertex inputs with six old lengths",flush=True)


if __name__=="__main__":
    positive()
    for i in (0,1,3,4):
        audit_conic(i)
