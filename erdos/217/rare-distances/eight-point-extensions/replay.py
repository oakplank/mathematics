"""Replay the current theorem from the two saved independent pattern enumerations."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
from time import monotonic
from core import EDGES, HERE, PRIOR, WORDS, extract, incidences, matrix, square
from conics import solve as conics
from chords import positive, audit_conic
from surface import pilot, projection
from finite import ONE, T, Plane, Poly, coordinates, hkey, solve as finite_surface
from sheared_surface import audit_patterns
from flint import __version__ as flint_version, fmpq, fmpq_mat


def baseline():
    from marked_geometry import geometry, read_classes
    from marked_eight import finite
    from relations import reduced_kernel
    first = read_classes(PRIOR/"marked-eight-words.txt",8)
    second = read_classes(PRIOR/"marked-joined.txt",8)
    assert first == second and len(first)==426
    dims,finite_real = Counter(),Counter()
    families = set()
    for w in sorted(first):
        if geometry(w,8)!="retained":
            continue
        d = matrix(w,8)
        K=reduced_kernel(d)
        k,n=len(set(w)),K.ncols()
        dims[k,n]+=1
        if n in (1,2):
            rows,dim=fmpq_mat(K.transpose()).rref()
            for _,roots,_ in finite(d,k,rows,dim,True):
                finite_real[k]+=roots
        elif n:
            families.add("".join(str(c+1) for c in w))
    assert families == set(WORDS)
    assert finite_real == {7:5,8:21}
    print("Two saved joins agree on all 426 marked classes; kernels",sorted(dims.items()),
          "finite real tuples",sorted(finite_real.items()),"finite ten-point completions 0",flush=True)


def control_surface():
    from marked_eight import completions
    x,y = Poly([2]),Poly([fmpq(1,3)])
    pts = coordinates(x,y)
    plane = Plane((ONE,ONE/2,ONE),T)
    stars,pairs = completions(plane,pts,True)
    expected=[(Poly([fmpq(-1,3)]),ONE),(Poly([fmpq(7,3)]),Poly([fmpq(-2,3)]))]
    assert stars=={tuple(map(hkey,p)) for p in expected} and not pairs
    vals=[hkey(plane.distance(p,q)) for p,q in combinations(pts+expected,2)]
    assert sorted(Counter(vals).values())==[1,1,2,3,3,5,6,6,8,10]
    assert plane.general(pts+expected)
    for p in expected:
        vals=[hkey(plane.distance(a,b)) for a,b in combinations(pts+[p],2)]
        assert sorted(Counter(vals).values())==[1,1,2,2,3,6,6,7,8]
    print("Surface rational control (2,1/3) has exactly the two predicted ninth points; their union has ten lengths.",flush=True)


def replay():
    start = monotonic()
    assert __debug__
    print("python-flint",flint_version,flush=True)
    baseline()
    positive()
    for i,word in enumerate(WORDS):
        _,L,F,P,bad=extract(word)
        print("Core",i,word,"palette",list(map(str,L)),"equation",F,"forced defects",bad,flush=True)
        if i==2:
            d=matrix([int(c)-1 for c in word],8)
            a,b,c=(L[d[j][k]] for j,k in ((4,5),(4,6),(5,6)))
            assert 4*a*b-(a+b-c)**2 == -4*F
            assert set(bad)=={(4,5,6),(4,5,7),(4,6,7),(5,6,7),(4,5,6,7)}
        else:
            assert not bad
    for i in (0,1,3,4):
        conics(i,True)
        audit_conic(i)
    assert not pilot()
    control_surface()
    primary = finite_surface(projection())
    audit = audit_patterns()
    assert primary == audit and len(primary)==390 and sum(map(len,primary.values()))==528
    def row(k,ids):
        slope,f,x,y = k
        return repr((slope,*[tuple(map(str,a)) for a in (f,x,y)],sorted(ids)))
    payload="\n".join(sorted(row(k,ids) for k,ids in primary.items()))
    print("The two eliminations agree on every eligible field and anchored assignment.",
          "SHA-256",sha256(payload.encode("ascii")).hexdigest(),flush=True)
    print("VERIFIED: no eight-point subset of a ten-point planar crescent can put 26 pairs in six lengths.")
    print("Elapsed seconds",round(monotonic()-start,1),flush=True)


if __name__=="__main__":
    replay()
