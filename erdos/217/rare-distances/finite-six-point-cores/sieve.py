"""Cover arbitrary additions by finite-field images with exact lift checks."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, count
from operator import truediv

from inputs import Poly, geometry, hkey
from templates import EDGES, Frame
from flint import fmpz, nmod_poly
from flint.types._gr import gr_nf_ctx


class BadPrime(Exception):
    pass


def dot4(row, vector):
    return sum(x*y for x,y in zip(row,vector))


def number_frame(plane, points, lengths):
    K = gr_nf_ctx.new(plane.f)
    generator = K.gen()
    def convert(poly):
        answer = K(0)
        for c in reversed(poly.coeffs()):
            answer = answer*generator+K(c)
        return answer
    return Frame([tuple(map(convert,p)) for p in points],
                 tuple(map(convert,(plane.a,plane.b,plane.c))),
                 list(map(convert,lengths)),lambda x:x,truediv)


def reductions(plane, points, lengths, start):
    for p in count(start,4):
        if not fmpz(p).is_prime():
            continue
        def coefficients(q):
            return [int(v.p)*pow(int(v.q),-1,p)%p for v in q.coeffs()]
        try:
            roots = nmod_poly(coefficients(plane.f),p).roots()
            for rt,multiplicity in roots:
                if multiplicity!=1:
                    continue
                root = int(rt)
                def at(q):
                    value = 0
                    for c in reversed(coefficients(q)):
                        value = (value*root+c)%p
                    return value
                z = list(map(at,lengths))
                if len(set([0,*z])) != 1+len(z):
                    continue
                H = tuple(map(at,(plane.a,plane.b,plane.c)))
                if (H[0]*H[2]-H[1]*H[1])%p==0:
                    continue
                frame = Frame([tuple(map(at,pt)) for pt in points],H,z,lambda x:x%p,
                              lambda x,y:x*pow(y%p,-1,p)%p)
                if all(row[2] for row in frame.forbidden[15:]):
                    yield p,root,frame
        except ValueError:  # A rational denominator vanishes at this prime.
            continue


def at_point(row,lift,p):
    real,imag = lift
    return dot4(row,real)%p + p*(dot4(row,imag)%p)


def project(model, t, p):
    (x,y),(v,w),_ = model
    a,b = t
    return ((x+a*v)%p,(y+a*w)%p,(b*v)%p,(b*w)%p)


def lift_image(point,H,p):
    x,y,s,t = point
    a,b,c = H
    u,v = a*x+b*y,b*x+c*y
    w,h = a*s+b*t,b*s+c*t
    return ((x,y,(x*u+y*v-s*w-t*h)%p,1),(s,t,2*(u*s+v*t)%p,0))


def distance(first,second,H,p):
    diff = tuple(a-b for a,b in zip(first,second))
    re,im = lift_image(diff,H,p)
    return re[2]+p*im[2]


def fits(counter,n):
    """Necessary even if distinct exact values have merged during reduction."""
    distinct = len(counter)
    if distinct!=n:
        return distinct<n
    return all(v<=n-i for i,v in enumerate(sorted(counter.values(), reverse=True)))


@lru_cache(None)
def coarsening(counts,cap):
    """A full residue class combines a subset of the true multiplicities."""
    remaining = [0]*len(counts)
    def place(k):
        if not k:
            return tuple(remaining)==counts
        seen = set()
        for i,bound in enumerate(counts):
            space = bound-remaining[i]
            if space>=k and space not in seen:
                seen.add(space)
                remaining[i] += k
                if place(k-1):
                    return True
                remaining[i] -= k
        return False
    return sum(counts)==cap*(cap+1)//2 and place(cap)


def qualified_image(frame, exact, p, cap):
    base = Counter(frame.D[i][j] for i,j in EDGES)
    anchors = {(*pt,0,0) for pt in frame.P}
    groups = {}
    checked = Counter()
    @lru_cache(None)
    def roots(h):
        if h==0:
            return [(0,0)]
        r = pow(h,(p+1)//4,p)
        if r*r%p==h:
            return [(r,0),(p-r,0)]
        assert r*r%p == (-h)%p
        return [(0,r),(0,p-r)]

    for ids in frame.ids():
        model = frame.make(ids)
        if model is None:
            if exact.make(ids) is not None:
                raise BadPrime("parallel lines merged")
            checked["parallel"] += 1
            continue
        h = model[2]
        if not h and ids[1]>=15:
            if exact.make(ids)[2]:
                raise BadPrime("two roots merged")
            checked["tangent"] += 1
        for root in roots(h):
            point = project(model,root,p)
            if point in anchors:
                # Core distances, including zero, are pairwise distinct by label
                # after reduction. The anchor therefore satisfies this template
                # exactly. Its distinct template roots have distinct images.
                continue
            groups.setdefault(point,[]).append(ids)

    pool = []
    for point,builders in groups.items():
        lift = lift_image(point,frame.H,p)
        rr,ii = lift
        star = tuple((rr[2]+n-2*(rr[0]*g[0]+rr[1]*g[1]))%p
                     + p*((ii[2]-2*(ii[0]*g[0]+ii[1]*g[1]))%p)
                     for n,g in zip(frame.norms,frame.grad))
        counts = Counter(star)
        if not fits(base+counts,cap):
            continue

        # A single template root above this image is enough if it satisfies all
        # the defining equations of every other template reaching the image.
        required = set(j for ids in builders[1:] for j in ids)-set(builders[0])
        forbidden = next((i for i,row in enumerate(frame.forbidden) if not at_point(row,lift,p)),None)
        if required or forbidden is not None:
            ids = builders[0]
            exact_model = exact.make(ids)
            constant,slope = exact.lift(exact_model)
            _,slope_mod = frame.lift(frame.make(ids))
            def certified(row,row_mod):
                u = dot4(row,constant)
                v = dot4(row,slope)
                h = exact_model[2]
                if not h or not v:
                    return not u
                # The requested expression vanishes at the selected residue
                # root. Its conjugate cannot also vanish if v survives.
                return not (u*u-h*v*v) and bool(dot4(row_mod,slope_mod)%p)
            for j in required:
                if not certified(exact.forms[j],frame.forms[j]):
                    raise BadPrime("distinct templates met spuriously")
                checked["template identity"] += 1
            if forbidden is not None:
                if not certified(exact.forbidden[forbidden], frame.forbidden[forbidden]):
                    raise BadPrime("spurious incidence")
                checked["collinear" if forbidden<15 else "cyclic"] += 1
                continue
        pool.append((point,star,builders[0]))
    return base,pool,checked


def joins(base,pool,H,p,cap,size,audit=False):
    """Build edges between compatible stars, then test cliques of the needed size."""
    names = {c:i for i,c in enumerate(base)}
    def bit(c):
        return 1<<names.setdefault(c,len(names))
    base_mask = sum(bit(c) for c in base)
    stars = [Counter(s) for _,s,_ in pool]
    masks = [base_mask | sum(bit(c) for c in star) for star in stars]
    pairs,adj = {},[set() for _ in pool]
    for i,mask in enumerate(masks):
        for j in range(i):
            common = mask|masks[j]
            if common.bit_count()>cap:
                continue
            e = distance(pool[i][0],pool[j][0],H,p)
            common |= bit(e)
            if common.bit_count()>cap:
                continue
            counts = base+stars[i]+stars[j]
            counts[e] += 1
            if fits(counts,cap):
                pairs[j,i] = e
                adj[j].add(i)
    def works(ids):
        counts = base.copy()
        for i in ids:
            counts.update(stars[i])
        counts.update(pairs[e] for e in combinations(ids,2))
        return fits(counts,cap) and (len(ids)<size or coarsening(tuple(sorted(counts.values())),cap))
    hits,triples = [],0
    if size==2:
        hits = [e for e in pairs if works(e)]
    else:
        for i,j in pairs:
            for k in adj[i]&adj[j]:
                if not works((i,j,k)):
                    continue
                triples += 1
                for l in adj[i]&adj[j]&adj[k]:
                    if works((i,j,k,l)):
                        hits.append((i,j,k,l))
    if audit and size==4:
        # This second ordering uses the two outside pairs (a,d) and (b,c).
        # It does not use the triangle list or its three-way compatibility test.
        cross = []
        for a,d in pairs:
            middle = [b for b in adj[a] if b<d and (b,d) in pairs]
            for b,c in combinations(sorted(middle),2):
                if (b,c) in pairs and works((a,b,c,d)):
                    cross.append((a,b,c,d))
        assert sorted(cross)==sorted(hits)
    return len(pairs),triples,hits


def solve(plane,points,lengths,cap=9,size=4,prime_start=1000000007,audit=True):
    assert prime_start%4==3
    exact = number_frame(plane,points,lengths)
    for p,root,frame in reductions(plane,points,lengths,prime_start):
        try:
            base,pool,checked = qualified_image(frame,exact,p,cap)
        except BadPrime:
            continue
        pairs,triples,hits = joins(base,pool,frame.H,p,cap,size,audit)
        return p,root,pool,pairs,triples,hits,checked
    raise RuntimeError("no usable prime")
