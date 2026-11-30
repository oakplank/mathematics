"""Exact non-60-degree ten-point example with three different missed vertices."""
from itertools import combinations
from flint import fmpq_poly,fmpz_poly
from exact import ExactShape
from pentagon_ambiguity import add,difference,sub
from points import roots

F=(81,-116,19,8,3,-4,1)
G=(-1,-4,-3,8,13,-52,15)
TABLE=((2,0,4,1,-1),(3,1,3,-1,0),(-1,1,5,3,2),
       (4,3,-1,1,-1),(0,2,-1,-1,1))


def run():
    assert all(len(fmpz_poly(list(f)).factor()[1])==1 for f in (F,G))
    assert sum(0<t<1 for t in roots(F))==1 and 0<roots(F)[0]<1
    assert sum(3<t<4 for t in roots(G))==1 and 3<roots(G)[1]<4
    box=ExactShape(F,0,G,1,1)
    assert box.field.b==fmpq_poly([1584,-401,-156,-10,52,-17])/360
    assert box.field.approx(box.r)>0
    assert all(not box.vanishes(sub(x,y)) for x,y in combinations(box.L,2))
    def d2(p,q):
        return box.norm(box.vector(p,q))
    for i in range(5):
        assert box.vanishes(sub(d2(box.core[i],box.core[(i+1)%5]),box.L[0]))
    edges=[difference(box.core[(i+1)%5][:2],box.core[i][:2]) for i in range(5)]
    for u,v in combinations(edges,2):
        two_dot=sub(add(box.L[0],box.L[0]),box.norm(difference(u,v)))
        assert not box.vanishes(sub(two_dot,box.L[0])) and not box.vanishes(add(two_dot,box.L[0]))
    allpoints=list(box.core)
    for row in TABLE:
        s=[i for i,k in enumerate(row) if k>=0]
        if len(s)==3:
            s.append(next(i for i in range(5) if i not in s))
        q=box.placement(box.core,box.L,s,[max(row[i],0) for i in s])
        assert not box.vanishes(q[2])
        for i,p in enumerate(box.core):
            assert [r for r in range(6) if box.vanishes(box.spoke(q,p,r))]==(
                [] if row[i]<0 else [row[i]])
        allpoints.append(q)
    for n in (3,4):
        assert all(not box.vanishes(box.incidence(group)) for group in combinations(allpoints,n))
    classes=[]
    for p,q in combinations(allpoints,2):
        numerator=d2(p,q)
        den=box.mul(p[2],q[2])
        denominator=box.mul(den,den)
        for idx,(a,b,k) in enumerate(classes):
            if box.vanishes(sub(box.mul(numerator,b),box.mul(a,denominator))):
                classes[idx]=a,b,k+1
                break
        else:
            classes.append((numerator,denominator,1))
    print("Sharp example: 3 distinct missed vertices (E,D,A); row counts 4,4,4,3,3.")
    print("120 nonzero area and 210 nonzero circle determinants. No directed core edges meet at 60 or 120 degrees.")
    print("Squared lengths on ten points:",len(classes),"with multiplicities",sorted(k for _,_,k in classes))


if __name__=="__main__":
    run()
