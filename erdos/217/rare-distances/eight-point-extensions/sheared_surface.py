"""Independent surface elimination in an orthogonal frame with one possible new radius."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
import sys
from core import EDGES, WORDS, wedge, sub
from finite import ONE, ZERO, T, Poly, as_uni, hkey, positive_embeddings, signature, tensor_fields
from flint import fmpq_mpoly_ctx

R = fmpq_mpoly_ctx.get(("s","t"))
s,t = R.gens()
Z,U = R.constant(0),R.constant(1)
SLOPE = 5
u,v = s-SLOPE*t,t
ANCH = (0,1,4)
REST = (2,3,5,6,7)
# Doubled horizontal coordinate and twice sqrt(3) times the vertical coordinate.
CORE = [(Z,Z),(2*U,Z),(2*u+v-2,3*v),(2*u+v,3*v),(U,3*U),
        (2*u+v-1,3*v-3),(u+2*v-1,3-3*u),(u-v+1,3*(u+v-1))]


def quad(pt):
    a,b = pt
    return 3*a*a+b*b


def incident(points):
    for a,b,c in combinations(points,3):
        yield wedge(sub(b,a),sub(c,a))
    for a,b,c,d in combinations(points,4):
        x,y,z = sub(b,a),sub(c,a),sub(d,a)
        yield quad(x)*wedge(y,z)+quad(y)*wedge(z,x)+quad(z)*wedge(x,y)


BASE = [quad(sub(CORE[i],CORE[j])) for i,j in EDGES]
L = [BASE[WORDS[-1].index(str(i+1))] for i in range(8)]
assert all(x==L[int(c)-1] for c,x in zip(WORDS[-1],BASE))
BAD = [*L,*(a-b for a,b in combinations(L,2)),*incident(CORE)]


def excess(values):
    counts = sorted(Counter(tuple(p.terms()) for p in values).values(),reverse=True)
    return len(counts)>9 or any(c>9-i for i,c in enumerate(counts))


def monic(p):
    return p/p.leading_coefficient()


def key(p):
    return tuple(monic(p).terms())


@lru_cache(maxsize=40000)
def unkey(k):
    return R.from_dict(dict(k))


@lru_cache(maxsize=40000)
def decompose(k):
    return tuple(key(f) for f,n in unkey(k).factor()[1])


def factors(p):
    return decompose(key(p)) if p and not p.is_constant() else ()


def build(ids):
    r0,r1,r4 = (L[i]/12 for i in ids)
    a = 1+r0-r1
    b = 2*(1+r0-r4)-a
    residual = 3*a*a+b*b-12*r0
    S = [12*r0+quad((x,y))-6*x*a-2*y*b for x,y in CORE]
    assert [S[i] for i in ANCH]==[L[i] for i in ids]
    return (a,b),residual,S


def constraints(S,n,h=None):
    reduce = (lambda x:x%h) if h is not None else (lambda x:x)
    # Spoke n may represent the ninth length. Every remaining spoke must match
    # an old length or spoke n. The case where all are old is included.
    rows = []
    for j in REST:
        if j == n:
            continue
        row = [reduce(S[j]-v) for v in [*L,S[n]]]
        if all(row):
            rows.append(row)
    if rows:
        return rows
    if not excess([reduce(x) for x in BASE+S]):
        return []
    row = [reduce(S[n]-d) for d in L]
    return [row] if all(row) else [[]]


@lru_cache(maxsize=100000)
def projected(k,e):
    h,p = unkey(k),unkey(e)
    r = h.resultant(p,1)
    assert r
    return frozenset(factors(r))


def bounds(k,rows):
    h = unkey(k)
    if not h.degrees()[1]:
        return {k}
    result = None
    for row in rows:
        allowed = {q for p in row if not p.is_constant() for q in projected(k,key(p))}
        result = allowed if result is None else result & allowed
        if not result:
            break
    return result


# In the following functions a tuple lists the coefficients of t in ascending
# order. Each coefficient is already reduced in K = Q[s]/F.
def trim(a):
    a = list(a)
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def evaluate_in_field(p,F):
    coef = [ZERO]*(int(p.degrees()[1])+1) if p else []
    for (i,j),c in p.terms():
        coef[j] = coef[j]+c*T**i
    return trim(c%F for c in coef)


def normalized(a,F):
    if not a or a[-1]==1:
        return a
    d,r,_ = a[-1].xgcd(F)
    assert d==1
    return tuple(c*r%F for c in a)


def quo_rem(a,b,F):
    assert b and b[-1]==1
    a = list(a)
    q = [ZERO]*max(0,len(a)-len(b)+1)
    while a and len(a)>=len(b):
        d,c = len(a)-len(b),a[-1]
        q[d] = c
        for j in range(len(b)-1):
            a[d+j] = (a[d+j]-c*b[j])%F
        a.pop()
        while a and not a[-1]:
            a.pop()
    return trim(q),tuple(a)


def gcd(a,b,F):
    while b:
        b = normalized(b,F)
        a,b = b,quo_rem(a,b,F)[1]
    return normalized(a,F)


def mul(a,b,F):
    if not a or not b:
        return ()
    c = [ZERO]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] = c[i+j]+x*y
    return trim(v%F for v in c)


def allowed_roots(H,rows,F):
    H = normalized(H,F)
    for row in rows:
        if len(H)<=1:
            break
        acc = (ONE,)
        for p in row:
            e = evaluate_in_field(p,F)
            acc = quo_rem(mul(acc,e,F),H,F)[1]
            if not acc:
                break
        H = gcd(H,acc,F)
    if len(H)>1:
        der = tuple(i*c for i,c in enumerate(H) if i)
        common = gcd(H,der,F)
        H,rem = quo_rem(H,common,F)
        assert not rem
    return H


def point_fields(F,H):
    if len(H)<=1:
        return
    if len(H)==2:
        yield F,T%F,-H[0]
        return
    # A root of H at an embedding of F must annul this univariate norm.
    ff = R.from_dict({(i,0):c for i,c in enumerate(F.coeffs())})
    hh = R.from_dict({(i,j):c for j,a in enumerate(H) for i,c in enumerate(a.coeffs())})
    r = ff.resultant(hh,0)
    assert r
    for f in factors(r):
        for q,x,y in tensor_fields(F,as_uni(f)):
            if not sum((a(x)*y**i for i,a in enumerate(H)),ZERO)%q:
                yield q,x,y


def finite_sections(k,rows,banned):
    h = unkey(k)
    for root in bounds(k,rows)-banned:
        F = as_uni(root)
        H = evaluate_in_field(h,F)
        if H:
            initial = [H]
            remaining = rows
        else:
            # The curve itself is vertical in this projection. One row supplies
            # finitely many initial univariate bounds; none can vanish identically.
            initial = [evaluate_in_field(p,F) for p in rows[0]]
            assert all(initial)
            remaining = rows[1:]
        for H in initial:
            yield from point_fields(F,allowed_roots(H,remaining,F))


def valid(q,z,w,ids):
    # Recompute the actual squared distances in the orthogonal frame.
    def ev(p):
        return sum((c*z**i*w**j for (i,j),c in p.terms()),ZERO)%q
    pts = [(ev(x),ev(y)) for x,y in CORE]
    core = [quad(sub(pts[i],pts[j]))%q for i,j in EDGES]
    old = [core[WORDS[-1].index(str(i+1))] for i in range(8)]
    if len(set(map(hkey,old)))!=8 or not all(old):
        return False
    a,b,c = [old[i]/12 for i in ids]
    x = 1+a-b
    pt = (x,2*(1+a-c)-x)
    spokes = [quad(sub(p,pt))%q for p in pts]
    if [spokes[i] for i in ANCH]!=[old[i] for i in ids] or not all(spokes):
        return False
    counts = sorted(Counter(map(hkey,core+spokes)).values(),reverse=True)
    if len(counts)>9 or any(c>9-i for i,c in enumerate(counts)):
        return False
    return all(d%q for d in incident([*pts,pt]))


def audit_patterns(assignments=None):
    rejected = {h for d in BAD for h in factors(d)}
    stats = Counter()
    found = defaultdict(set)
    for ids in assignments if assignments is not None else product(range(8),repeat=3):
        pt,g,S = build(ids)
        extra_bad = list(incident([*CORE,pt]))
        if not all(extra_bad):
            continue
        banned = rejected | {h for d in extra_bad for h in factors(d)}
        seen = set()
        for n in REST:
            if g:
                branches = factors(g)
            else:
                first = constraints(S,n)
                assert first,("plane addition",ids,n)
                branches = {h for p in first[0] for h in factors(p)}
            for k in set(branches)-banned:
                rows = constraints(S,n,unkey(k))
                assert rows,("curve addition",ids,n,unkey(k))
                if not all(rows):
                    continue
                for q,z,w in finite_sections(k,rows,banned):
                    local = hkey(q),hkey(z),hkey(w)
                    if local in seen:
                        continue
                    seen.add(local)
                    stats["field candidates"]+=1
                    if not positive_embeddings(q,ONE) or not valid(q,z,w,ids):
                        continue
                    shape = signature(q,(z-SLOPE*w)%q,w)
                    found[shape].add(ids)
    print("Sheared orthogonal audit",dict(stats),"eligible fields",len(found),
          "anchored assignment-field pairs",sum(map(len,found.values())),flush=True)
    return dict(found)


if __name__=="__main__":
    audit_patterns()
