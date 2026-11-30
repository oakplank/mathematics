"""Exact projections for an arbitrary added point on the two-parameter family."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
import sys
from core import EDGES, WORDS, extract, incidences, matrix, norm, square, sub, wedge
from flint import fmpq_mpoly_ctx

C = fmpq_mpoly_ctx.get(("u","v"))
u,v = C.gens()
O,I = C.constant(0),C.constant(1)
P = [(O,O),(I,O),(u-1,v),(u,v),(O,I),(u,v-1),(u+v-1,1-u),(1-v,u+v-1)]
D = matrix([int(x)-1 for x in WORDS[-1]],8)
BASE = [square(P[a],P[b]) for a,b in EDGES]
L = [BASE[WORDS[-1].index(str(i+1))] for i in range(8)]
assert all(s==L[D[a][b]] for (a,b),s in zip(EDGES,BASE))
ANCHOR = (0,1,4)
OTHERS = tuple(i for i in range(8) if i not in ANCHOR)


def check_chart():
    _, L0,F,P0,bad = extract(WORDS[-1])
    args = L[1:4]
    assert not F.compose(*args) and not bad
    assert [s.compose(*args) for s in L0] == L
    assert [(a.compose(*args),b.compose(*args)) for a,b in P0] == P
    # The inverse chart uses vertex 3 itself. Check both compositions, including
    # every real point on the original quadric, without a variable denominator.
    assert all(not (z.compose(*P0[3])-target)%F for z,target in zip(L,L0))
    assert all(not (z.compose(*P0[3])-target)%F for p,p0 in zip(P,P0) for z,target in zip(p,p0))
    group = [q for q in permutations(range(8)) if len({
        (D[i][j],D[q[i]][q[j]]) for i,j in EDGES}) == 8]
    triangles = {tuple(sorted(q[i] for i in ANCHOR)) for q in group}
    assert len(group) == 48 and len(triangles) == 8
    assert all(any(set(t)<=set(s) for t in triangles) for s in combinations(range(8),5))
    return group


def star(ids):
    a,b,c = [L[i] for i in ids]
    pt = (1+a-2*b+c)/3,(1+a+b-2*c)/3
    return pt,[square(p,pt) for p in P]


def fit_labels(values):
    counts = sorted(Counter(values).values(),reverse=True)
    return len(counts)<=9 and all(n<=9-i for i,n in enumerate(counts))


def key(p):
    return tuple(p.terms())


@lru_cache(maxsize=50000)
def from_key(k):
    return C.from_dict(dict(k))


def monic(p):
    return p/p.leading_coefficient()


@lru_cache(maxsize=50000)
def factor_keys(k):
    return tuple(key(monic(q)) for q,n in from_key(k).factor()[1])


def factors(p):
    return factor_keys(key(monic(p))) if p and not p.is_constant() else ()


def more_inc(pt):
    for a,b in combinations(P,2):
        yield wedge(sub(b,a),sub(pt,a))
    for a,b,c in combinations(P,3):
        d,e,f = sub(b,a),sub(c,a),sub(pt,a)
        yield norm(d)*wedge(e,f)+norm(e)*wedge(f,d)+norm(f)*wedge(d,e)


CORE_BAD = {h for p in [*L, *(a-b for a,b in combinations(L,2)),
                        *(a for _,a in incidences(P))] for h in factors(p)}


def requirements(S, h):
    """Each group lists alternatives. At least one must vanish in each group."""
    reduce = (lambda p:p%h) if h is not None else (lambda p:p)
    old = {key(reduce(x)) for x in L}
    free = {}
    for s in S:
        k = key(reduce(s))
        if k not in old:
            free[k] = s
    if len(free) >= 2:
        for a,b in combinations(free.values(),2):
            yield [*(a-d for d in L),*(b-d for d in L),a-b]
        return
    if not fit_labels([key(reduce(d)) for d in BASE+S]):
        # Core values remain distinct. The sole additional value can only merge with an old one.
        yield [s-d for s in free.values() for d in L]


def section(ids):
    pt,S = star(ids)
    bad = list(more_inc(pt))
    if any(not d for d in bad):
        return [],[],[]
    g = S[0]-L[ids[0]]
    if g:
        branches = set(factors(g))
    else:
        groups = list(requirements(S,None))
        assert groups,("unrestricted surface addition",ids)
        branches = {h for f in groups[0] for h in factors(f)}
    curves,isolated,skipped = [],[],[]
    for k in sorted(branches-CORE_BAD):
        h = from_key(k)
        if any(not f%h for f in bad):
            continue
        groups = list(requirements(S,h))
        if not groups:
            curves.append(k)
        elif all(groups):
            isolated.append((k,groups))
        else:
            skipped.append(k)
    return curves,isolated,skipped


def pilot():
    group = check_chart()
    stats = Counter()
    curves = defaultdict(set)
    for ids in product(range(8),repeat=3):
        a,b,c = section(ids)
        for k in a:
            curves[k].add(ids)
        stats["curve visits"] += len(a)
        stats["point sections"] += len(b)
        stats["incompatible sections"] += len(c)
    print("Surface normalized at an old equilateral triple:",dict(stats),"curve factors",len(curves),flush=True)
    for k,ids in curves.items():
        print(from_key(k),len(ids),sorted(ids),flush=True)
    return curves


@lru_cache(maxsize=100000)
def resultant_factors(k,d,eliminate):
    h,p = from_key(k),from_key(d)
    r = h.resultant(p,eliminate)
    assert r
    return factors(r)


def project(k,groups,axis,banned):
    h = from_key(k)
    if h.degrees()[axis]==0:
        return {k}-banned
    bound = None
    for group in groups:
        possible = {f for p in group if not p.is_constant()
                    for f in resultant_factors(k,key(monic(p)),axis)}-banned
        bound = possible if bound is None else bound & possible
        if not bound:
            break
    return bound


def projection(cover=None):
    check_chart()
    boxes = defaultdict(set)
    for ids in cover if cover is not None else product(range(8),repeat=3):
        curves,sections,_ = section(ids)
        assert not curves,(ids,curves)
        pt,S = star(ids)
        banned = CORE_BAD | {h for d in more_inc(pt) for h in factors(d)} if sections else set()
        for k,groups in sections:
            xs = project(k,groups,1,banned)
            if not xs:
                continue
            ys = project(k,groups,0,banned)
            for a,b in product(xs,ys):
                boxes[a,b].add(ids)
    print("Projection boxes",len(boxes),"box-template visits",sum(map(len,boxes.values())),
          "degree pairs",sorted(Counter(
          (from_key(a).total_degree(),from_key(b).total_degree()) for a,b in boxes).items()),flush=True)
    return boxes


if __name__ == "__main__":
    if "--boxes" in sys.argv:
        projection()
    else:
        pilot()
