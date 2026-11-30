"""Check the cubic control, forced coincidences, and a failed radius word."""
from itertools import combinations,product
from math import isqrt
from project import CENTERS, chart, locally_possible, projections, row_cover, word
from eighteen import EXPECTED, POINTS, cubic, evaluate, verify


def run():
    verify()
    # Independent enumerations of the four forbidden local equality patterns.
    for s in combinations(range(5),4):
        permitted=0
        for r in product(range(6),repeat=4):
            d=word(s,r)
            bad=False
            for x in range(6):
                if any(len({d(x,y) for y in group})==1
                       for group in combinations(set(range(6))-{x},4)):
                    bad=True
                    break
            if not bad:
                for x,y in combinations(range(6),2):
                    for h,k,l in combinations(set(range(6))-{x,y},3):
                        if (all(d(x,v)==d(y,v) for v in (h,k,l))
                            or all(d(v,h)==d(v,k)==d(v,l) for v in (x,y))):
                            bad=True
                            break
                    if bad:
                        break
            if not bad:
                bad=any(all(d(u,v)==d(w,z) for u,v,w,z in
                            ((a,b,c,e),(a,c,b,e),(a,e,b,c)))
                        for a,b,c,e in combinations(range(6),4))
            assert locally_possible(s,r)==(not bad)
            permitted+=not bad
        assert permitted==1223
    x,y=chart.a,chart.b
    # Both first equations have degree zero in y and vanish together on
    # x=0. The third equation cuts that line in one point.
    constants=[x*(x-1),x*(x+1),y-2]
    assert [0,1] in projections(constants,1) and [-2,1] in projections(constants,0)
    # On y=0 the residual x*(U-1)+y is generically true only for U=1.
    # At x=0 it holds also for U=-1. Keep the zero of its U coefficient.
    assert [0,1] in projections([y,x],1) and [0,1] in projections([y,x],0)
    assert (x*(-1-1)+y)(0,0)==0 and (x*(-1-1)+y)(1,0)!=0
    for p in range(11,3000):
        if any(p%d==0 for d in range(2,isqrt(p)+1)):
            continue
        us = [u for u in range(p) if cubic(u)%p==0]
        ys = [v for v in range(p) if v*v%p==3]
        if not (us and ys):
            continue
        u, v = us[0], ys[0]
        raw = [(evaluate(x,u)%p,v*evaluate(y,u)%p) for x,y in POINTS]
        dx,dy = (raw[1][i]-raw[0][i] for i in range(2))
        s = (dx*dx+dy*dy)%p
        if not s:
            continue
        inv = pow(s,-1,p)
        sites = [(((x-raw[0][0])*dx+(y-raw[0][1])*dy)*inv%p,
                  ((y-raw[0][1])*dx-(x-raw[0][0])*dy)*inv%p) for x,y in raw]
        cx,cy = sites[2]
        ex,ey = sites[4]
        if cx==0 or (1+ex)%p==0:
            continue
        a,b = cy*pow(cx,-1,p)%p, ey*pow(1+ex,-1,p)%p
        def distance(i,j):
            return sum((x-y)**2 for x,y in zip(sites[i],sites[j]))%p
        if len({distance(i,j) for i,j in combinations(range(10),2)}) != 18:
            continue
        if any(int(f(a,b))%p==0 for f in (chart.p,chart.q,chart.j,4*chart.h-chart.j,chart.rad)):
            continue
        break
    else:
        raise AssertionError("Could not embed the calibration points in the chosen prime range.")
    def cover_contains(data):
        shared,aa,bb = data
        def vanishes(coeffs,value):
            return sum(c*pow(value,i,p) for i,c in enumerate(coeffs))%p==0
        return (any(sum(c*pow(a,i,p)*pow(b,j,p) for (i,j),c in f)%p==0 for f in shared)
                or any(vanishes(f,a) for f in aa) and any(vanishes(f,b) for f in bb))
    lengths = [distance(0,1)]+[distance(i,j) for i,j in chart.DIAGONALS]
    for i,row in enumerate(EXPECTED,5):
        actual = tuple(lengths.index(distance(i,j)) if distance(i,j) in lengths else -1 for j in range(5))
        assert actual==row
        if row.count(-1)==1:
            r = tuple(row[j] for j in CENTERS)
            assert locally_possible(CENTERS,r)
            assert cover_contains(row_cover(*chart.equations(CENTERS,r)))
    old = tuple(lengths.index(distance(3,j)) for j in CENTERS)
    assert not any(v for pair in chart.equations(CENTERS,old) for v in pair)
    assert not locally_possible(CENTERS,old)
    impossible = (0,0,0,0)
    assert not locally_possible(CENTERS,impossible)
    assert not cover_contains(row_cover(*chart.equations(CENTERS,impossible)))
    print("Three actual four-spoke words pass the projection cover at p =",p,
          "and a,b =",a,b,". The omitted original passes the relaxed equations.")
    print("Strict local checks reject the original and four equal radii. The latter also fails the cubic projection.")
    print("Independent local tests agree on all 6480 words. Vertical-coefficient and sheet-switch controls pass.")


if __name__=="__main__":
    run()
