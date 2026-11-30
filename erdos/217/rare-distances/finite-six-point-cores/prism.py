"""Exclude four arbitrary additions to two unit equilateral triangles a unit apart."""
from collections import Counter
from itertools import combinations

from inputs import Plane, Poly, hkey
from curves import ONE, T, ZERO, all_distances, at_factor, core_inc, single_events
from extend import R, ZERO as RZERO, quadratic, search as real_search
from checks import chord_candidates


def family():
    den = 1+T+T*T
    dx,dy = 1-T*T,T*T+2*T
    base = [(ZERO,ZERO),(den,ZERO),(ZERO,den)]
    P = [*base,*[(x+dx,y+dy) for x,y in base]]
    vals = all_distances(P)
    lengths = list({hkey(x):x for x in vals}.values())
    multiplicities = Counter(map(hkey,vals))
    assert multiplicities[hkey(den*den)]==9 and sorted(multiplicities.values())==[1]*6+[9]
    assert all(core_inc(P,lengths))
    return P,lengths


def complete(plane,P,pool):
    """Test subsets of every size on the actual specialized coordinates."""
    def key(p):
        return tuple(map(hkey,p))
    points = list({key(p):p for p in pool if p is not None}.values())
    base = Counter(hkey(plane.distance(p,q)) for p,q in combinations(P,2))
    stars = [Counter(hkey(plane.distance(p,q)) for q in P) for p in points]
    stages = [{():base}]
    def ok(d):
        return () not in d and len(d)<=9 and all(a<=9-i for i,a in enumerate(sorted(d.values(),reverse=True)))
    for size in range(1,5):
        passed = {}
        for ids,counts in stages[-1].items():
            for j in range(ids[-1]+1 if ids else 0,len(points)):
                group = (*ids,j)
                if size>1 and (j,) not in stages[1]:
                    continue
                current = counts+stars[j]
                current.update(hkey(plane.distance(points[j],points[i])) for i in ids)
                if ok(current) and plane.general([*P,*[points[i] for i in group]]):
                    passed[group] = current
        stages.append(passed)
    return {key(points[i]) for (i,) in stages[1]}, [len(s) for s in stages[1:]]


def real_sample(t):
    P,L = family()
    def ev(poly):
        v=RZERO
        for c in reversed(poly.coeffs()):
            v=v*t+R(c)
        return v
    real = [tuple(map(ev,p)) for p in P]
    actual,hits = real_search(real,(R(1),R(1)/2,R(1)))
    assert not hits
    return {tuple(map(repr,p)) for p in actual},ev


def main():
    P,L = family()
    generic,special,banned = single_events(P,L)
    assert not generic
    trial = set(special)
    print("Prism generic additions",len(generic),"exceptional factors",len(trial),flush=True)
    total = [0]*4
    for h in sorted(trial,key=lambda q:(len(q),q)):
        f = Poly(list(h))
        fixed = [(x%f,y%f) for x,y in P]
        plane = Plane((ONE,ONE/2,ONE),f)
        pool = [at_factor(p,f) for p in [*generic,*special.get(h,[])]]
        keys,stats = complete(plane,fixed,pool)
        assert not stats[-1],(f,stats)
        # Rebuild the pool from the coordinates by two independent constructions.
        direct,_,_ = plane.search(list(reversed(fixed)))
        assert keys=={tuple(map(hkey,p)) for p in direct}
        chord = chord_candidates(plane,fixed,[z%f for z in L],9)
        chord_keys,chord_stats = complete(plane,fixed,chord)
        assert (keys,stats)==(chord_keys,chord_stats)
        total = [a+b for a,b in zip(total,stats)]
    print("Prism exceptions, total eligible stars, pairs, triples, quartets:",len(trial),*total,flush=True)
    assert total==[150,0,0,0] and len(trial)==90
    for f in [Poly([-2,1]),Poly([-29,13]),Poly([19,8]),Poly([-7,-4,2])]:
        h = hkey(f/f.leading_coefficient())
        assert all(q%f for q in core_inc(P,L))
        for t in quadratic(f[2],f[1],f[0]):
            actual,ev = real_sample(t)
            predicted = {(repr(ev(x)/ev(w)),repr(ev(y)/ev(w)))
                         for x,y,w in special.get(h,[]) if ev(w)}
            assert actual==predicted,(h,repr(t),actual,predicted)
            print("Real prism control",repr(t),"eligible",len(actual),"ten-point hits 0",flush=True)


if __name__=="__main__":
    main()
