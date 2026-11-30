"""Evaluate raw coordinates exactly. The metric is a positive quadratic form."""
from collections import Counter
from fractions import Fraction
from itertools import combinations,product


PALASTI = ((0,2),(2,0),(4,0),(5,5),(3,9),(1,7),(3,7),(2,4))
NEAR = ((0,0),(3,0),(0,3),(-1,5),(-4,5),(2,-4),(1,4),(4,-2),(3,3),(1,7))


def inspect(points, metric):
    a, b, c = metric
    assert a > 0 and 4*a*c > b*b
    def norm(x, y):
        return a*x*x + b*x*y + c*y*y
    def area(p, q, r):
        return (q[0]-p[0])*(r[1]-p[1]) - (q[1]-p[1])*(r[0]-p[0])
    count = Counter(norm(p[0]-q[0],p[1]-q[1]) for p,q in combinations(points,2))
    lines = [group for group in combinations(range(len(points)),3)
             if area(*(points[i] for i in group)) == 0]
    circles = []
    for group in combinations(range(len(points)),4):
        p,q,r,s = [points[i] for i in group]
        # Translate p to zero and expand the lifted determinant down its last column.
        det = sum(sign * norm(u[0]-p[0],u[1]-p[1]) * area(p,v,w)
                  for sign,u,v,w in [(1,q,r,s),(-1,r,q,s),(1,s,q,r)])
        if det == 0:
            circles.append(group)
    return dict(sorted(count.items())), lines, circles


def near_high(radius,vertex):
    def rotate(q):return (-q[0]-q[1],q[0])
    def orbit(q):return [q,rotate(q),rotate(rotate(q))]
    def square(p,q):
        u,v=p[0]-q[0],p[1]-q[1]
        return u*u+u*v+v*v
    p=[(0,0),*orbit((radius,0)),*orbit(vertex)]
    palette,lines,circles=inspect(p,(1,1,1))
    assert len(palette)==7 and not lines and not circles
    found=set()
    for u,v in ((radius,0),vertex):
        den=3*(u*u+u*v+v*v)
        for r,s,t in product(palette,repeat=3):
            m,n=s-r,t-s
            w=(Fraction(u*m-v*n,den),Fraction(u*n+v*m+v*n,den))
            if sum(square(w,z) in palette for z in p)>=6 and not any(inspect(p+[w],(1,1,1))[1:]):
                found.add(w)
    return found


if __name__ == "__main__":
    small = inspect(PALASTI, (3,0,1))
    bad = inspect(NEAR,(1,1,1))
    print("Palasti:",small)
    print("Ten-point near miss:",bad)
    assert sorted(small[0].values()) == list(range(1,8)) and small[1:] == ([],[])
    assert sorted(bad[0].values()) == list(range(1,10))
    assert bad[1] == [(1,6,7),(3,6,8)] and bad[2] == [(0,6,7,8),(1,2,6,8)]
    assert near_high(1,(2,5))==set()
    assert near_high(7,(13,12))=={(18,-13),(-5,18),(-13,-5)}
    print("Two-orbit controls: zero near-high eighth points off the conic and exactly three on the t=2 conic core.")
