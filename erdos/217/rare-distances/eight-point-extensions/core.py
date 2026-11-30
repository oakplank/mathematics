"""Recover the normalized palettes and point coordinates from the six words."""
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "eight-point-patterns"
sys.path.insert(0, str(PRIOR))
from marked_geometry import matrix
from relations import palette, reduced_kernel
from flint import fmpq_mat, fmpq_mpoly_ctx
from controls import PALASTI, inspect

WORDS = (
    "1231124321142514254152637738",
    "1231124541245161252142752368",
    "1231144341225544552152637738",
    "1231214351415142255245673378",
    "1231234341452642462436743158",
    "1231424521662161264142746648",
)
assert len(WORDS) == 6
EDGES = tuple(combinations(range(8), 2))


def norm(p):
    x, y = p
    return x*x + x*y + y*y


def sub(p, q):
    return p[0]-q[0], p[1]-q[1]


def wedge(p, q):
    return p[0]*q[1] - p[1]*q[0]


def square(p, q):
    return norm(sub(p, q))


def incidences(points):
    for size in (3, 4):
        for ids in combinations(range(len(points)), size):
            v = [sub(points[i], points[ids[0]]) for i in ids[1:]]
            if size == 3:
                yield ids, wedge(*v)
            else:
                yield ids, sum(norm(v[i])*wedge(v[(i+1)%3], v[(i+2)%3]) for i in range(3))


def extract(word):
    d = matrix(tuple(int(j)-1 for j in word), 8)
    K = reduced_kernel(d)
    rows, dim = fmpq_mat(K.transpose()).rref()
    piv = [next(i for i in range(rows.ncols()) if rows[j,i]) for j in range(dim)]
    k = sum(p < 8 for p in piv)
    assert piv[:k] == list(range(k)) and (k, dim) in ((3, 7), (4, 16))
    C = fmpq_mpoly_ctx.get(("x", "y", "z")[:k-1])
    basis = [C.constant(1), *C.gens()]
    L = [sum(rows[j,i]*basis[j] for j in range(k)) for i in range(8)]
    mons = [L[a]*L[b]*L[c] for a,b,c in palette(8)[0]]
    eq = [m - sum(rows[j,i]*mons[p] for j,p in enumerate(piv)) for i,m in enumerate(mons)]
    F = next(f for f in eq if f and f.total_degree() == 2)
    F = F / F.leading_coefficient()
    assert all(not f % F for f in eq)
    assert d[0][1] == d[0][4] == d[1][4] == 0
    D = [[L[c] if c >= 0 else C.constant(0) for c in row] for row in d]
    def coords(a, b, c):
        # Difference of squared distances to (0,0), (1,0), (0,1).
        return (1+a-2*b+c)/3, (1+a+b-2*c)/3
    P = [coords(D[0][i],D[1][i],D[4][i]) for i in range(8)]
    assert all(not (square(P[i],P[j])-D[i][j]) % F for i,j in EDGES)
    bad = [ids for ids,v in incidences(P) if not v % F]
    return C, L, F, P, bad


if __name__ == "__main__":
    small = inspect(PALASTI,(3,0,1))
    assert sorted(small[0].values()) == list(range(1,8)) and small[1:] == ([],[])
    print("Palasti raw distances:",small,flush=True)
    for i, word in enumerate(WORDS):
        C,L,F,P,bad = extract(word)
        print(i,word,"palette",*map(str,L),"equation",F,"incidences",bad,flush=True)
        print("points",[(str(a),str(b)) for a,b in P],flush=True)
