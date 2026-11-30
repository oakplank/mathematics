"""Independent coordinate searches, parameter specializations and planted completions."""
from collections import Counter
from itertools import combinations, product
import sys

from curves import (
    ONE, ZERO, Poly, all_distances, at_factor, core_inc, curve, fits, hkey,
    test_pool,
)
from overlap import HERE
from rigid import Plane, inverse
from extend import R, ZERO as REAL_ZERO, search as real_circle_search


def point_key(p):
    return tuple(map(hkey,p))


def chord_candidates(plane,P,old,cap):
    """Two old circles, solved from affine spoke values along their common chord."""
    a,b,c,f = plane.a,plane.b,plane.c,plane.f
    def dot(p,q):
        return (p[0]*(a*q[0]+b*q[1])+p[1]*(b*q[0]+c*q[1])) % f
    def sub(p,q):
        return p[0]-q[0],p[1]-q[1]
    edges = list(combinations(range(len(P)),2))
    for i,j in edges:
        origin = P[i]
        v = sub(P[j],origin)
        w = (-(b*v[0]+c*v[1])%f,(a*v[0]+b*v[1])%f)
        length = dot(v,v)
        div_length = inverse(2*length,f)
        div_height = inverse(dot(w,w),f)
        diffs = [sub(origin,p) for p in P]
        offset = [dot(d,d) for d in diffs]
        shift = [2*dot(v,d) for d in diffs]
        slope = [2*dot(w,d) for d in diffs]
        inverses = {}
        for s,t in combinations([ZERO,*slope],2):
            d = s-t
            k = hkey(d)
            if d and k not in inverses:
                inv = inverse(d,f)
                inverses[k],inverses[hkey(-d)] = inv,-inv
        # On the perpendicular bisector, equate any other two spokes.
        mid = tuple((origin[n]+v[n]/2)%f for n in range(2))
        for k,l in edges:
            s = slope[k]-slope[l]
            if s:
                t = ((offset[l]-offset[k]+(shift[l]-shift[k])/2)*inverses[hkey(s)])%f
                yield tuple((mid[n]+t*w[n])%f for n in range(2))
        for r,s in product(old,repeat=2):
            alpha = (length+r-s)*div_length%f
            height = (r-alpha*alpha*length)*div_height%f
            if not height:  # A tangent circle pair gives three collinear points.
                continue
            forms = [(v0,ZERO) for v0 in old]
            loc = [hkey(v0) for v0 in old]
            seen = {(k,()) for k in loc}
            for h,m,d in zip(offset,shift,slope):
                const = (r+h+alpha*m)%f
                key = hkey(const),hkey(d)
                if key not in seen:
                    seen.add(key)
                    forms.append((const,d))
                    if len(forms) == cap+1:
                        break
            assert len(forms) == cap+1
            roots = set()
            for (x,h),(y,k) in combinations(forms,2):
                if h==k:
                    continue
                t = (y-x)*inverses[hkey(h-k)]%f
                if t*t%f==height and hkey(t) not in roots:
                    roots.add(hkey(t))
                    yield tuple((origin[n]+alpha*v[n]+t*w[n])%f for n in range(2))
                    if len(roots)==2:
                        break


def chord_check(key,plane,P,reference,pair_count):
    base = [plane.distance(p,q) for p,q in combinations(P,2)]
    old = list({hkey(v):v for v in base}.values())
    qualified = {}
    for p in chord_candidates(plane,P,old,9):
        k = point_key(p)
        if k in qualified:
            continue
        star = [plane.distance(p,q) for q in P]
        if fits(base+star) and plane.general([*P,p]):
            qualified[k] = p
    assert set(qualified)=={point_key(p) for p in reference},key
    pairs = 0
    stars = [([plane.distance(p,q) for q in P],p) for p in qualified.values()]
    for (s,p),(r,q) in combinations(stars,2):
        if fits(base+s+r+[plane.distance(p,q)]):
            pairs += 1
    assert pairs==pair_count
    for triple in combinations(qualified.values(),3):
        vals = [plane.distance(p,q) for p,q in combinations([*P,*triple],2)]
        if sorted(Counter(map(hkey,vals)).values())==list(range(1,10)):
            assert not plane.general([*P,*triple])


def evaluate(poly,root):
    out = REAL_ZERO
    for coeff in reversed(poly.coeffs()):
        out = out*root+R(coeff)
    return out


def family_audit(index,P,L,generic,special,trial):
    stars_checked = 0
    # Independently rebuild all stars at each retained factor from the actual
    # specialized coordinates. The order of the seven anchors is reversed.
    for h in sorted(trial,key=lambda a:(len(a),a)):
        f = Poly(list(h))
        fixed = [(x%f,y%f) for x,y in P]
        plane = Plane((ONE,ONE/2,ONE),f)
        direct,pairs,hits = plane.search(list(reversed(fixed)))
        projected,old_pairs,old_hits = test_pool(fixed,[at_factor(p,f) for p in [*generic,*special.get(h,[])]],f)
        assert pairs == old_pairs and not hits and not old_hits
        assert {point_key(p) for p in direct} == {point_key(p) for p in projected},(index,h)
        stars_checked += len(direct)
    # Check both square roots of every circle intersection over the real
    # algebraic numbers, at two parameters chosen before this audit.
    for n,d in [(29,13),(-19,8)]:
        t = R(n)/d
        f = Poly([-n,d])
        assert all(q%f for q in core_inc(P,L))
        assert hkey(f/f.leading_coefficient()) not in trial
        realP = [(evaluate(x,t),evaluate(y,t)) for x,y in P]
        direct,hits = real_circle_search(realP,(R(1),R(1)/2,R(1)))
        projected = {(repr(evaluate(x,t)/evaluate(w,t)),repr(evaluate(y,t)/evaluate(w,t)))
                     for x,y,w in generic if evaluate(w,t)}
        assert not hits and {(repr(x),repr(y)) for x,y in direct} == projected
    print("Family audit",index+1,"all factors",len(trial),"specialized stars",stars_checked,
          "held-out real-circle searches 2",flush=True)


def palasti():
    sys.path.insert(0,str(HERE.parent))
    from palasti import PALASTI
    plane = Plane(tuple(Poly([k]) for k in (3,0,1)),Poly([0,1]))
    full = [tuple(Poly([k]) for k in p) for p in PALASTI]
    recovered = 0
    for ids in combinations(range(8),5):
        core = [full[i] for i in ids]
        k = len({hkey(plane.distance(p,q)) for p,q in combinations(core,2)})
        if k < 6:
            continue
        pool,_,hits = plane.search(core,cap=7)
        missing = {point_key(p) for i,p in enumerate(full) if i not in ids}
        assert any({point_key(pool[i]) for i in t}==missing for t in hits),ids
        recovered += 1
    assert recovered == 31
    print("Palasti: all",recovered,"eligible five-point subsets recovered the omitted three as a true eight-point crescent.")
    small = 0
    for i in range(8):
        core = full[:i]+full[i+1:]
        distances = Counter(hkey(plane.distance(p,q)) for p,q in combinations(core,2))
        if len(distances)==6:
            pool,pairs,hits = plane.search(core)
            assert full[i] in pool and not hits
            small += 1
            print("Palasti: omit zero-based vertex",i,"distance:count",
                  sorted((int(k[0]),v) for k,v in distances.items()),"stars",len(pool),"pairs",pairs,"ten-point triples",len(hits))
    assert small == 2
