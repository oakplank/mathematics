"""Standalone integer certificate for the three-miss, 18-incidence construction."""
from collections import Counter
from itertools import combinations,product

# (c0,...,c5) means sum(cj * a**j). One side has length 480.
F=(81,-116,19,8,3,-4,1)
Z=(0,)*6
P=[
    (Z,Z), ((480,0,0,0,0,0),Z),
    ((717,-138,-78,0,21,-6),(486,21,-24,-30,18,-3)),
    ((-183,292,42,-40,1,4),(546,-219,36,-30,18,-3)),
    ((-675,250,90,20,-35,10),(330,-5,-60,-10,10,-5)),
    ((48,133,-12,-10,4,1),(-561,164,114,-20,-13,8)),
    ((-6,-21,24,30,-18,3),(717,-138,-78,0,21,-6)),
    ((-627,383,78,10,-31,11),(-231,159,54,-30,-3,3)),
    ((924,-91,-36,-50,32,-7),(777,-378,-18,0,21,-6)),
    ((432,-133,12,10,-4,-1),(561,-164,-114,20,13,-8)),
]


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def mul(a,b):
    p=[0]*11
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            p[i+j]+=x*y
    for k in reversed(range(6,11)):
        for j in range(6):
            p[k-6+j]-=F[j]*p[k]
    return tuple(p[:6])


def area(a,b,c):
    return sub(mul(sub(b[0],a[0]),sub(c[1],a[1])),mul(sub(b[1],a[1]),sub(c[0],a[0])))


def d2(a,b):
    x,y=(sub(u,v) for u,v in zip(a,b))
    return add(mul(x,x),mul(y,y))


def run():
    # A reducible sextic has a monic factor of degree at most 3 over F7.
    for n in (1,2,3):
        for lower in product(range(7),repeat=n):
            f=list(F)
            for k in reversed(range(n,7)):
                for j in range(n):
                    f[k-n+j]=(f[k-n+j]-f[k]*lower[j])%7
            assert any(x%7 for x in f[:n])
    assert F[0]>0 and sum(F)<0
    # F is monic and irreducible over Q; every nonzero residue remains
    # nonzero at any real root. The sign change gives a root in (0,1).
    assert all(area(*t)!=Z for t in combinations(P,3))
    for a,b,c,d in combinations(P,4):
        terms=[mul(d2(x,d),area(d,y,z)) for x,y,z in ((a,b,c),(b,c,a),(c,a,b))]
        assert add(add(terms[0],terms[1]),terms[2])!=Z
    L=[d2(P[i],P[j]) for i,j in ((0,1),(0,2),(0,3),(1,3),(1,4),(2,4))]
    assert len(set(L))==6 and all(d2(P[i],P[(i+1)%5])==L[0] for i in range(5))
    rows=[]
    for q in P[5:]:
        row=[d2(p,q) for p in P[:5]]
        rows.append(tuple(L.index(x) if x in L else -1 for x in row))
    assert rows==[(2,0,4,1,-1),(3,1,3,-1,0),(-1,1,5,3,2),(4,3,-1,1,-1),(0,2,-1,-1,1)]
    counts=Counter(d2(p,q) for p,q in combinations(P,2))
    assert sorted(counts.values())==[1]*11+[2,3,3,5,5,6,10]
    edges=[tuple(sub(x,y) for x,y in zip(P[(i+1)%5],P[i])) for i in range(5)]
    for u,v in combinations(edges,2):
        dot=add(mul(u[0],v[0]),mul(u[1],v[1]))
        assert add(dot,dot) not in (L[0],sub(Z,L[0]))
    print("Integer-coordinate-polynomial replay: irreducible mod 7, real root, 3 different misses, 18/25 matches, 18 distances; all 330 general-position checks pass.")


if __name__=="__main__":
    run()
