"""Split each product of two univariate root sets into exact number fields."""
from collections import Counter
from itertools import product
import sys
from core import EDGES, HERE, WORDS
from surface import fit_labels, projection
sys.path.insert(0,str(HERE.parent/"six-distance-cores"))
from rigid import ONE, ZERO, Plane, Poly, hkey, positive_embeddings
from flint import fmpq_mat

T = Poly([0,1])


def as_uni(k):
    p = [0]*(max(sum(e) for e,c in k)+1)
    for e,c in k:
        p[sum(e)] = c
    return Poly(p)


def tensor_fields(A,B):
    a,b = A.degree(),B.degree()
    assert A.leading_coefficient() == B.leading_coefficient() == 1
    if a == 1:
        yield B,Poly([-A[0]]),T%B
        return
    if b == 1:
        yield A,T%A,Poly([-B[0]])
        return
    # Basis u^i v^j in the rational algebra Q[u,v]/(A,B).
    n = a*b
    U,V = fmpq_mat(n,n),fmpq_mat(n,n)
    for i,j in product(range(a),range(b)):
        e = i*b+j
        if i+1 < a:
            U[e,e+b]=1
        else:
            for k in range(a):
                U[e,k*b+j]=-A[k]
        if j+1 < b:
            V[e,e+1]=1
        else:
            for k in range(b):
                V[e,i*b+k]=-B[k]
    for slope in range(1,2+n*(n-1)//2):
        M = U+slope*V
        e0 = fmpq_mat([[1]+[0]*(n-1)])
        rows = [e0.entries()]
        e = e0
        for _ in range(1,n):
            e = e*M
            rows.append(e.entries())
        powers = fmpq_mat(rows)
        if powers.det():
            break
    else:
        raise AssertionError("distinct embeddings have a separating rational slope")
    inv = powers.inv()
    pu,pv = (Poly((e0*F*inv).entries()) for F in (U,V))
    char = M.charpoly()
    assert char.degree() == n and char.gcd(char.derivative()) == 1
    for f,m in char.factor()[1]:
        x,y = pu%f,pv%f
        assert m == 1 and not A(x)%f and not B(y)%f and not (x+slope*y-T)%f
        yield f,x,y


def coordinates(x,y):
    return [(ZERO,ZERO),(ONE,ZERO),(x-1,y),(x,y),(ZERO,ONE),(x,y-1),
            (x+y-1,1-x),(1-y,x+y-1)]


def qualified(f,x,y,assignments):
    pts = coordinates(x,y)
    # Degree-one fields can give polynomial constants as inputs to this routine.
    plane = Plane((ONE,ONE/2,ONE),f)
    values = [plane.distance(pts[a],pts[b]) for a,b in EDGES]
    lengths = [values[WORDS[-1].index(str(k+1))] for k in range(8)]
    if not all(lengths) or len(set(map(hkey,lengths)))!=8:
        return None
    base = list(map(hkey,values))
    stars = {}
    for i,j,k in assignments:
        a,b,c = lengths[i],lengths[j],lengths[k]
        p = ((1+a-2*b+c)/3,(1+a+b-2*c)/3)
        if plane.distance(p,pts[0]) != a:
            continue
        S = [plane.distance(p,q) for q in pts]
        if all(S) and fit_labels(base+list(map(hkey,S))) and plane.general([*pts,p]):
            stars[tuple(map(hkey,p))] = p
    return (plane,pts,stars) if stars else None


def signature(f,x,y):
    """A canonical key for a conjugacy class of ordered coordinate pairs."""
    n = f.degree()
    def row(p):
        return [p[i] for i in range(n)]
    for slope in range(1+n*(n-1)//2+1):
        generator = (x+slope*y)%f
        powers = [ONE]
        for _ in range(n):
            powers.append(powers[-1]*generator%f)
        change = fmpq_mat([row(p) for p in powers[:-1]])
        if change.det():
            inv = change.inv()
            def express(p):
                return Poly((fmpq_mat([row(p)])*inv).entries())
            return (slope,hkey(T**n-express(powers[-1])),hkey(express(x)),hkey(express(y)))
    raise AssertionError("coordinates must generate their field")


def solve(boxes,audit=True):
    from marked_eight import completions
    counts = Counter()
    report = {}
    example = None
    for (A,B),ids in boxes.items():
        for f,x,y in tensor_fields(as_uni(A),as_uni(B)):
            counts["field factors"]+=1
            result = qualified(f,x,y,ids)
            if result is None:
                continue
            plane,pts,anchored = result
            real = positive_embeddings(f,ONE)
            if not real:
                continue
            sig = signature(f,x,y)
            assert sig not in report
            palette = [plane.distance(pts[a],pts[b]) for a,b in EDGES]
            old = [palette[WORDS[-1].index(str(k+1))] for k in range(8)]
            report[sig] = {tuple(old.index(plane.distance(p,pts[i])) for i in (0,1,4))
                           for p in anchored.values()}
            counts["eligible fields"]+=1
            counts["real ordered charts"]+=real
            counts["anchored stars over real charts"]+=real*len(anchored)
            stars,pairs = completions(plane,pts)
            assert set(anchored)<=stars and not pairs,(A,B,f,pts,pairs)
            counts["all stars over real charts"]+=real*len(stars)
            if audit:
                other,p2 = completions(plane,list(reversed(pts)),True)
                assert other==stars and not p2
            if f.degree()==1 and (example is None or
                    sum(len(str(t)) for t in (x,y)) < example[0]):
                example = sum(len(str(t)) for t in (x,y)),str(x),str(y),sorted(stars)
    print("Surface finite check",dict(counts),"ten-point completions 0","chord audit",audit,flush=True)
    print("Rational control (u,v,admissible points):",example[1:],flush=True)
    return report


if __name__=="__main__":
    solve(projection(),"--no-audit" not in sys.argv)
