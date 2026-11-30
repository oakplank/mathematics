"""Parametrize the eleven residual conics and enumerate all parameter events."""
from collections import Counter, defaultdict
from itertools import combinations
import sys

from overlap import HERE, PREVIOUS
sys.path.insert(0, str(PREVIOUS))
from cores import analyze, cross, det3
from relations import decode
from families import (
    T, ONE, ZERO, Poly, all_distances, at_factor, core_inc, factors, hkey,
    inc_for_star, qnorm, spokes, templates,
)


def curve(index):
    key = int((HERE / "residual.txt").read_text().split()[index])
    z, conic, eq, nz, pos = analyze(key)
    assert all(not p % conic for p in eq) and any((p // conic).is_constant() for p in eq)
    assert all(p % conic for p in nz + pos)
    if index in (0, 10):
        # t=u-v, so the parabola is a graph in this coordinate.
        den = 3 * ONE
        u = T*T + T + 1
        v = (T-1)**2
    elif 1 <= index <= 7:
        # v = 1 + t*u. The omitted vertical line has u=0.
        den = T*T-T+1
        u = 3*ONE
        v = den + 3*T
    else:
        # v = 4/3 + t*(u-1/3). The omitted line repeats a core length.
        e = -1 if index == 8 else 1
        h = T*T + e*T + 1
        den = 3*h
        u = h + 3*(2+e*T)
        v = 4*h + 3*T*(2+e*T)
    def homogeneous(p, degree):
        return sum((c * u**a * v**b * den**(degree-a-b)
                    for (a,b),c in p.to_dict().items()), ZERO)
    assert not homogeneous(conic, 2)
    d = decode(key, 7)
    assert d[0][1] == d[0][2] == d[1][2] == 0 and z[0] == 1
    values = [homogeneous(p, 1) for p in z]
    coords = []
    for i in range(7):
        def dist(j):
            return ZERO if i == j else values[d[i][j]]
        s, r = den + dist(0) - dist(1), den + dist(0) - dist(2)
        coords.append((2*s-r, 2*r-s))
    lengths = [9*den*v for v in values]
    assert all(qnorm(coords[i][0]-coords[j][0], coords[i][1]-coords[j][1]) == lengths[d[i][j]]
               for i,j in combinations(range(7),2))
    return coords, lengths


def fits(vals):
    counts = Counter(hkey(x) for x in vals)
    return () not in counts and len(counts) <= 9 and all(
        n <= 9-i for i,n in enumerate(sorted(counts.values(), reverse=True)))


def equality_factors(vals):
    unique = {hkey(x):x for x in vals}
    # If ten different polynomial values occur, two out of any ten must merge.
    # With nine or fewer, specialization may change a partial multiplicity test.
    subset = sorted(unique.values(), key=lambda x: x.degree())[:10]
    return {h for a,b in combinations(subset,2) for h in factors(a-b)}


def single_events(P, L):
    catalog = {}
    for point, check in templates(P, L):
        k = tuple(map(hkey,point))
        if k not in catalog:
            catalog[k] = point, set()
        catalog[k][1].add(None if check is None else (check[0],hkey(check[1])))
    distances = all_distances(P)
    banned = {h for p in core_inc(P,L) for h in factors(p)}
    generic, special = [], defaultdict(list)
    for p, checks in catalog.values():
        star = spokes(p,P)
        if not all(star):
            continue
        w2 = p[2]**2
        full = [w2*x for x in distances] + star
        circles = [] if None in checks else [star[i]-w2*Poly(list(x)) for i,x in checks]
        fixed = bool(circles) and all(circles)
        if not fixed and fits(full):
            if all(inc_for_star(p,P)):
                generic.append(p)
            # An identically degenerate point cannot become nondegenerate.
            continue
        trials = ({h for f in circles for h in factors(f)} if fixed
                  else equality_factors(full)) - banned
        incidence = None
        for h in trials:
            f = Poly(list(h))
            if not p[2] % f or not fits([x % f for x in full]):
                continue
            if incidence is None:
                incidence = list(inc_for_star(p,P))
            if all(x % f for x in incidence):
                special[h].append(p)
    return generic, special, banned


def frame(P, extras):
    denominator = ONE
    for _,_,w in extras:
        denominator *= w // denominator.gcd(w)
    return [(denominator*x,denominator*y) for x,y in P] + [
        (x*(denominator//w),y*(denominator//w)) for x,y,w in extras]


def higher_events(P, generic, banned, known):
    factors_found = set(known)
    pairs = set()
    persistent_hits = []
    for size in (2,3):
        for group in combinations(range(len(generic)),size):
            if size == 3 and any(pair not in pairs for pair in combinations(group,2)):
                continue
            points = frame(P,[generic[i] for i in group])
            distances = all_distances(points)
            if not all(distances):
                continue
            incidence = list(core_inc(points,[]))
            if not all(incidence):
                continue
            if fits(distances):
                if size == 2:
                    pairs.add(group)
                else:
                    persistent_hits.append(group)
                continue
            if size == 3 and len(set(map(hkey,distances))) <= 9:
                continue
            for h in equality_factors(distances) - banned - factors_found:
                f = Poly(list(h))
                if fits([x % f for x in distances]) and all(x % f for x in incidence):
                    factors_found.add(h)
    return factors_found, len(pairs), persistent_hits


def test_pool(P, pool, f):
    """Coordinates in Q[t]/f. Test all triples of distinct eligible extras."""
    def distances(p,q):
        return qnorm(p[0]-q[0],p[1]-q[1]) % f
    base = [x % f for x in all_distances(P)]
    assert fits(base)
    unique = {tuple(map(hkey,p)):p for p in pool if p is not None}
    candidates, stars = [], []
    for p in unique.values():
        s = [distances(p,q) for q in P]
        if fits(base+s) and all(x % f for x in inc_for_star((*p,ONE),P)):
            candidates.append(p)
            stars.append(s)
    links = {(i,j):distances(candidates[i],candidates[j]) for i,j in combinations(range(len(stars)),2)}
    pairs = {ij for ij,v in links.items() if fits(base+stars[ij[0]]+stars[ij[1]]+[v])}
    hits = []
    for i,j,k in combinations(range(len(stars)),3):
        tri = ((i,j),(i,k),(j,k))
        if all(e in pairs for e in tri) and fits(base+stars[i]+stars[j]+stars[k]+[links[e] for e in tri]):
            points = [*P,candidates[i],candidates[j],candidates[k]]
            if all(x % f for x in core_inc(points,[])):
                hits.append((i,j,k))
    return candidates, len(pairs), hits


def solve(index, audit=None):
    P,L = curve(index)
    generic,special,banned = single_events(P,L)
    trial, generic_pairs, hits = higher_events(P,generic,banned,special)
    if hits:
        raise AssertionError(("persistent witness",index,hits))
    totals = [0,0]
    for h in sorted(trial, key=lambda h:(len(h),h)):
        f = Poly(list(h))
        base = [(x%f,y%f) for x,y in P]
        pool = [at_factor(p,f) for p in [*generic,*special.get(h,[])]]
        stars, pairs, found = test_pool(base,pool,f)
        if found:
            raise AssertionError(("isolated candidate",index,h,found))
        totals[0] += len(stars)
        totals[1] += pairs
    result = len(generic), len(special), generic_pairs, len(trial), *totals
    print("Conic",index+1,"generic stars, special factors, generic pairs, all factors, isolated star and pair totals:",*result,flush=True)
    if audit:
        audit(index,P,L,generic,special,trial)
    return result


if __name__ == "__main__":
    for i in list(map(int,sys.argv[1:])) or range(11):
        solve(i)
