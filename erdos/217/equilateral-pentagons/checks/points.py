"""Reconstruct and test real shapes inside a rectangular algebraic cover."""
from functools import lru_cache
from itertools import combinations, product
from flint import arb, ctx, fmpz_poly
from project import chart, locally_possible

ctx.prec = 120
SUPPORTS = tuple(combinations(range(5),4))
ROWS = {s:{r for r in product(range(6),repeat=4) if locally_possible(s,r)} for s in SUPPORTS}


def roots(coeffs):
    return precision_roots(coeffs,ctx.prec)


@lru_cache(maxsize=None)
def precision_roots(coeffs,bits):
    assert ctx.prec==bits
    out = []
    for c, m in fmpz_poly(list(coeffs)).complex_roots():
        assert m==1
        if c.imag==0:
            out.append(c.real)
        else:
            assert not c.imag.contains(0)
    out.sort(key=float)
    assert all(x<y for x,y in zip(out,out[1:]))
    return tuple(out)


def sub(p,q):
    return p[0]-q[0], p[1]-q[1]


def norm(p):
    return p[0]*p[0]+p[1]*p[1]


def dist(p,q):
    return norm(sub(p,q))


def cross(p,q):
    return p[0]*q[1]-p[1]*q[0]


def dot(p,q):
    return p[0]*q[0]+p[1]*q[1]


def shapes(a,b):
    unit = 0*a+1
    c = 2/(1+a*a), 2*a/(1+a*a)
    e = (1-b*b)/(1+b*b), 2*b/(1+b*b)
    u,v = sub(e,c)
    w = u*u+v*v
    if w>4:
        return
    if not (w>0 and w<4):
        yield 0,None
        return
    t = (4/w-1).sqrt()
    for sign in (-1,1):
        d = (c[0]+e[0]-sign*t*v)/2, (c[1]+e[1]+sign*t*u)/2
        yield sign, ((0*unit,0*unit),(unit,0*unit),c,d,e)


def palette(sites):
    return (0*sites[1][0]+1, *(dist(sites[i],sites[j]) for i,j in chart.DIAGONALS))


def locate(core, s, lengths, r):
    # Homogeneous equations avoid division by a possibly vanishing area.
    i,j,k,l = s
    u,v,w = (sub(core[t],core[i]) for t in (j,k,l))
    den = 2*cross(u,v)
    f = norm(u)+lengths[r[0]]-lengths[r[1]]
    g = norm(v)+lengths[r[0]]-lengths[r[2]]
    p = f*v[1]-g*u[1], g*u[0]-f*v[0]
    return norm(p)-den*den*lengths[r[0]], 2*dot(w,p)-den*(norm(w)+lengths[r[0]]-lengths[r[3]])


def usable_masks(core, lengths):
    """Outer bound via two unit-side bases. A returned mask can be spurious."""
    found = set()
    for i,j,remaining in ((0,1,(2,3,4)),(2,3,(0,1,4))):
        d = sub(core[j],core[i])
        for ri,rj in product(range(6),repeat=2):
            x = (1+lengths[ri]-lengths[rj])/2
            hh = lengths[ri]-x*x
            if hh<0:
                continue
            h = hh.nonnegative_part().sqrt()
            for sign in (-1,1):
                q = (core[i][0]+x*d[0]-sign*h*d[1],core[i][1]+x*d[1]+sign*h*d[0])
                matches = {}
                for k in remaining:
                    value = dist(q,core[k])
                    matches[k] = tuple(n for n,v in enumerate(lengths) if value.overlaps(v))
                matches.update({i:(ri,),j:(rj,)})
                for k,l in combinations(remaining,2):
                    s = tuple(sorted((i,j,k,l)))
                    if s not in found and any(r in ROWS[s] for r in product(*(matches[v] for v in s))):
                        found.add(s)
    return found
