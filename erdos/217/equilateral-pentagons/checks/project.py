"""Exact isolated-point and curve cover for one four-spoke role."""
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import sys
from time import perf_counter

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent / "geometry"))
import pentagon_curves as chart
from right_angle_exceptions import DIAGONALS

CENTERS = (0, 1, 2, 4)
CORE = {(i, j): (1 + DIAGONALS.index((i, j)) if (i, j) in DIAGONALS else 0)
        for i, j in combinations(range(5), 2)}


def word(support, radii):
    d = CORE.copy()
    d.update({(i,5): k for i, k in zip(support, radii)})
    miss = next(i for i in range(5) if i not in support)
    d[miss,5] = 6
    return lambda i,j: d[min(i,j), max(i,j)]


def locally_possible(support, radii):
    d = word(support, radii)
    for i in range(6):
        if max(Counter(d(i,j) for j in range(6) if j!=i).values()) >= 4:
            return False
    for i,j in combinations(range(6),2):
        others = set(range(6)) - {i,j}
        if sum(d(i,k)==d(j,k) for k in others) >= 3:
            return False
        if max(Counter((d(i,k),d(j,k)) for k in others).values()) >= 3:
            return False
    for i,j,k,l in combinations(range(6),4):
        if d(i,j)==d(k,l) and d(i,k)==d(j,l) and d(i,l)==d(j,k):
            return False
    return True


def reduced(poly):
    return chart.remove_collapsed_factors(poly).primitive()[1]


def key2(poly):
    return [[[int(i),int(j)],int(c)] for (i,j),c in sorted(poly.to_dict().items())]


def key1(poly, var):
    data = poly.to_dict()
    assert all(e[var]==0 for e in data)
    return [int(data.get(tuple(0 if v==var else d for v in range(2)),0))
            for d in range(int(poly.degrees()[1-var])+1)]


def curves(poly):
    return [f for f,_ in poly.factor()[1]]


def projections(eqs, var):
    # Each nonzero resultant must vanish at every projected common zero.
    res = None
    for f,g in combinations(eqs,2):
        # Two constants in the eliminated variable can both specialize to
        # zero. Their common coefficient factor is then essential.
        if f.degrees()[var]==0 and g.degrees()[var]==0:
            h=f.gcd(g)
        else:
            h=f.resultant(g,var)
        if h:
            res = h if res is None else res.gcd(h)
    if res is None:
        f = eqs[0]
        for c in range(1,1+int(f.total_degree())+2):
            g = eqs[1]+c*eqs[2]
            if f.gcd(g).total_degree()==0:
                res = f.resultant(g,var)
                break
    assert res
    return [key1(f,var) for f in curves(res)]


def row_cover(left, right):
    raw = chart.projection_equations(left,right)
    eqs = [reduced(e) for e in raw if e]
    assert eqs, "An identically successful original vertex passed the local checks."
    gcd = eqs[0]
    for e in eqs[1:]:
        gcd = gcd.gcd(e)
    eqs = [e//gcd for e in eqs]
    shared = [key2(f) for f in curves(gcd)]
    if any(e.total_degree()==0 for e in eqs):
        return shared, [], []
    return shared, projections(eqs,1), projections(eqs,0)


def equations(s,audit=False):
    if audit:
        return ((r,*chart.equations(s,r)) for r in product(range(6),repeat=4))
    return chart.metric_residuals(s,chart.plane,chart.points,chart.squares)


def run(audit=False):
    support = CENTERS
    rows = []
    tic = perf_counter()
    for radii,left,right in equations(support,audit):
        if not locally_possible(support, radii):
            continue
        shared,aa,bb = row_cover(left,right)
        rows.append((radii,shared,aa,bb))
        if len(rows)%100==0:
            print(len(rows), round(perf_counter()-tic,2), flush=True)
    tag="audit-" if audit else ""
    (BASE/(tag+"projection.json")).write_text(json.dumps(rows,separators=(",",":")),encoding="utf8")
    print("Projected", len(rows),"of 1296 words.",round(perf_counter()-tic,2),"seconds")


if __name__=="__main__":
    run("--audit" in sys.argv)
