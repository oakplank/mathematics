"""Positive tests for five-anchor recovery and an actual ten-point near miss."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt

from inputs import factors, geometry, rows
from pilot import METRIC, PALASTI
from sieve import solve
from templates import Frame
from cores import cross, det3


def dist(a,b,H):
    x,y = a[0]-b[0],a[1]-b[1]
    return x*x*H[0]+2*x*y*H[1]+y*y*H[2]


def defects(P,H):
    triples = [s for s in combinations(range(len(P)),3) if not cross(*(P[i] for i in s))]
    circles = []
    for s in combinations(range(len(P)),4):
        o = P[s[0]]
        if not det3(*[(P[i][0]-o[0],P[i][1]-o[1],dist(P[i],o,H)) for i in s[1:]]):
            circles.append(s)
    return triples,circles


def locate(P,H,lengths,allow_center=False):
    """Solve on three fixed noncollinear anchors, using three radii or a circumcenter."""
    answer = set()
    for a,b,c in combinations(P,3):
        def line(q):
            dx,dy = q[0]-a[0],q[1]-a[1]
            return (2*(H[0]*dx+H[1]*dy),2*(H[1]*dx+H[2]*dy),
                    dist(q,(0,0),H)-dist(a,(0,0),H))
        u,v,z = line(b)
        s,t,e = line(c)
        det = u*t-v*s
        assert det
        def meet(first,second):
            return F(first*t-second*v,det),F(u*second-s*first,det)
        if allow_center:
            answer.add(meet(z,e))
        for ra,rb,rc in product(lengths,repeat=3):
            pt = meet(z+ra-rb,e+ra-rc)
            if dist(pt,a,H)==ra:
                answer.add(pt)
    return answer


def nested():
    def lengths(P,H):
        return set(dist(p,q,H) for p,q in combinations(P,2))
    total = 0
    for five in combinations(PALASTI,5):
        old = lengths(five,METRIC)
        if len(old)<6:
            continue
        possible = locate(five,METRIC,old,True)
        for sixth in set(PALASTI)-set(five):
            six = [*five,sixth]
            high = lengths(six,METRIC)
            if len(high)==7:
                assert sixth in possible and set(PALASTI)-set(six) <= locate(six,METRIC,high)
                total += 1
    assert total==60
    H = (1,F(1,2),1)
    five = [(1,0),(-1,1),(0,-1),(-3,1),(-4,3)]
    old = lengths(five,H)
    assert old=={3,4,7,13,16,19} and not any(defects([*five,(0,0)],H))
    assert (0,0) not in locate(five,H,old) and (0,0) in locate(five,H,old,True)
    seven = [(0,0),(1,0),(0,1),(2,5),(7,-2),(5,-6),(6,-1)]
    assert not any(defects(seven,H))
    deletions = [len(lengths(seven[:i]+seven[i+1:],H)) for i in range(7)]
    assert deletions==[7,6,6,6,6,6,6] and len(lengths(seven,H))==7
    print("Five-anchor recovery passed all 60 nested Palasti choices and the two-old-spoke circumcenter control.")
    print("Standalone seven-point control, lengths after each single deletion:",deletions)


def rational_near_miss():
    word = "112231242534166"
    _,_,factor = next(row for row in factors(rows()) if row[0]==word)
    plane,P,z = geometry(word,factor)
    def rational(v):
        assert v.degree()<=0
        return F(int(v[0].p),int(v[0].q))
    H = tuple(map(rational,(plane.a,plane.b,plane.c)))
    core = [tuple(map(rational,q)) for q in P]
    exact = Frame(core,H,list(map(rational,z)),lambda q:q,lambda a,b:a/b)
    p,_,pool,_,_,hits,_ = solve(plane,P,z)
    assert len(hits)==2
    for group in hits:
        pts = list(core)
        for i in group:
            image,_,ids = pool[i]
            m,v,h = exact.make(ids)
            h = F(h)
            t = F(isqrt(h.numerator),isqrt(h.denominator))
            assert t*t==h
            for root in set([t,-t]):
                pt = tuple(a+b*root for a,b in zip(m,v))
                if tuple(q.numerator*pow(q.denominator,-1,p)%p for q in pt)+(0,0)==image:
                    pts.append(pt)
                    break
        assert len(pts)==10
        counts = Counter(dist(a,b,H) for a,b in combinations(pts,2))
        collinear,cyclic = defects(pts,H)
        print("Rational quartet, squared-length counts",sorted(counts.values()),
              "collinear",collinear,"zero circle determinants",cyclic)
        assert sorted(counts.values())==list(range(1,10)) and (collinear or cyclic)
        print("Rational points",[(str(x),str(y)) for x,y in pts],"metric",tuple(map(str,H)))


def partial_nine():
    P = [(0,0),(7,0),(0,7),(7,-7),(11,2),(11,-5),(13,-11),(6,-11),(18,-5)]
    H = (1,F(1,2),1)
    assert not any(defects(P,H))
    def counts(points,metric):
        return Counter(dist(p,q,metric) for p,q in combinations(points,2))
    def signature(counts_):
        return tuple(sorted((F(v,min(counts_)),n) for v,n in counts_.items()))
    previous = {signature(counts(t,METRIC)) for t in combinations(PALASTI,7)}
    seven = [counts(t,H) for t in combinations(P,7)]
    assert all(signature(s) not in previous for s in seven)
    assert Counter(map(len,seven))=={7:7,8:29}
    assert sorted(counts(P,H).values(),reverse=True)==[9,7,5,4,3,3,3,2]
    assert max(Counter((p[0]+q[0],p[1]+q[1]) for p,q in combinations(P,2)).values())<4
    names = {}
    word = "".join(str(names.setdefault(dist(p,q,H),len(names)+1)) for p,q in combinations(P[:6],2))
    assert word=="111231145236641" and len(counts(P[:7],H))==7
    assert any(w==word for w,_,_ in factors(rows()))
    print("Nine-point control: general position; all 36 seven-subsets pass; finite word",word)


if __name__=="__main__":
    rational_near_miss()
    nested()
    partial_nine()
