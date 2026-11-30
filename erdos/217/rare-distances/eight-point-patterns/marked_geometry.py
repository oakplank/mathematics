"""Exact plane tests after three matching edges are removed from a nine-point set."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import argparse
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "five-distance-cores"))
from relations import determinants, palette
from flint import fmpq_mat, nmod_mat


def renumber(values):
    names = {}
    return tuple(names.setdefault(x, len(names)) for x in values)


def matrix(colors, n):
    d = [[-1] * n for _ in range(n)]
    for (i, j), c in zip(combinations(range(n), 2), colors, strict=True):
        d[i][j] = d[j][i] = c
    return d


@lru_cache(None)
def orders(marked,n):
    extra = sorted(set(range(n)).difference(*marked))
    pairs_count = n-6
    assert len(marked) == pairs_count and len(extra) == n-2*pairs_count
    edges = list(combinations(range(n), 2))
    out = []
    for three in permutations(extra):
        for pairs in permutations(marked):
            for flip in range(1 << pairs_count):
                v = list(three)
                for i, ab in enumerate(pairs):
                    v.extend(ab[::-1] if flip >> i & 1 else ab)
                out.append(tuple(edges.index(tuple(sorted((v[a], v[b])))) for a, b in edges))
    assert len(out) == {7:240,8:192,9:288}[n]
    return out


def canonical(word):
    n = {21:7,28:8,36:9}[len(word)]
    marked = tuple(e for e, c in zip(combinations(range(n),2),word) if c >= "7")
    return min(renumber(word[i] for i in perm) for perm in orders(marked,n))


def linear_constraints(d, k):
    """Equations in squared lengths from parallelograms and equilateral centroids."""
    n = len(d)
    terms = set()
    for a, b, c, e in combinations(range(n), 4):
        for h, j, m in ((b,c,e), (c,b,e), (e,b,c)):
            if d[a][j] == d[h][m] and d[a][m] == d[h][j]:
                terms.add(((a,1),(h,1),(j,-1),(m,-1)))
        for center in (a,b,c,e):
            u, v, w = (t for t in (a,b,c,e) if t != center)
            if d[u][v] == d[u][w] == d[v][w] and d[u][center] == d[v][center] == d[w][center]:
                terms.add(((u,1),(v,1),(w,1),(center,-3)))
    rows = set()
    for relation in terms:
        for j in range(1,n):
            row = [0] * k
            for i, value in relation:
                if i != j:
                    row[d[i][j]] += value
                if i:
                    row[d[i][0]] -= value
            if any(row):
                rows.add(tuple(row))
    return sorted(rows)


def forced_equality(rows, k):
    if not rows:
        return False
    reduced, rank = fmpq_mat(rows).rref()
    pivots = [next(i for i in range(k) if reduced[j,i]) for j in range(rank)]
    free = [i for i in range(k) if i not in pivots]
    values = [tuple(-reduced[pivots.index(i),j] for j in free) if i in pivots
              else tuple(int(i == j) for j in free) for i in range(k)]
    return any(not any(v) for v in values) or any(a == b for a,b in combinations(values,2))


def nine_sign_check(classes):
    """The sole nine-point word left by unequal-length checks forces a negative square."""
    for w in sorted(classes):
        k = len(set(w))
        constraints = linear_constraints(matrix(w,9),k)
        if forced_equality(constraints,k):
            continue
        rows, rank = fmpq_mat(constraints).rref()
        assert rank == k-1 and all(rows[i,i]==1 for i in range(k-1))
        vector = [-rows[i,k-1] for i in range(k-1)] + [1]
        assert any(x<0 for x in vector)
        print("Only other squared-length ratio:",[str(29*x) for x in vector], flush=True)


def gram_rows(colors, n):
    k = max(colors) + 1
    monos, indices, _, _ = palette(k)
    rows = []
    for minor in determinants(n):
        row = [0]*len(monos)
        for a,b,c,coeff in minor:
            row[indices[colors[a]][colors[b]][colors[c]]] += coeff
        rows.append(row)
    return rows


def geometry(colors, n, prime=1009):
    k = max(colors) + 1
    d = matrix(colors, n)
    linear = linear_constraints(d, k)
    if forced_equality(linear,k):
        return "affine"
    # Cubics from the two-dimensional Gram matrix. A full rank modulo p gives
    # an integer minor nonzero over the rationals, hence over the reals.
    monos, indices, _, _ = palette(k)
    rows = gram_rows(colors,n)
    for constraint in linear:
        for a in range(k):
            for b in range(a,k):
                row = [0]*len(monos)
                for c,v in enumerate(constraint):
                    row[indices[a][b][c]] += v
                rows.append(row)
    coeff = nmod_mat(rows,prime)
    return "cubic" if coeff.rank() == len(monos) else "retained"


def controls():
    from controls import PALASTI
    colors = []
    lengths = []
    for (x,y),(u,v) in combinations(PALASTI,2):
        lengths.append(3*(x-u)**2+(y-v)**2)
    colors = renumber(lengths)
    assert geometry(colors,8) == "retained"
    values = list(dict.fromkeys(lengths))
    mons = palette(len(values))[0]
    evaluations = [values[i]*values[j]*values[k] for i,j,k in mons]
    assert all(sum(c*v for c,v in zip(row,evaluations)) == 0 for row in gram_rows(colors,8))
    assert all(sum(c*v for c,v in zip(row,values)) == 0 for row in linear_constraints(matrix(colors,8),len(values)))
    print("Palasti positive control passed at its true squared distances.", flush=True)


def read_classes(path,n):
    words = set()
    for line in path.read_text(encoding="ascii").splitlines():
        fields = line.split()
        if not fields:
            continue
        if (fields[0] == str(n) or (n==9 and fields[0]=="WORD")
                or (n==8 and fields[0]=="EIGHT")):
            words.add(fields[-1])
    return {canonical(w) for w in words}


def classify(path,n,compare):
    classes = read_classes(path,n)
    if compare:
        other = read_classes(compare,n)
        assert other == classes, (len(other-classes),len(classes-other))
        print("Both enumerations give the same set of",len(classes),"classes.",flush=True)
    print("Distinct classes up to marked-pair symmetries:",len(classes),flush=True)
    if n==9:
        nine_sign_check(classes)
    tallies = Counter()
    for colors in sorted(classes):
        result = geometry(colors,n)
        kind = len(set(colors))
        tallies[kind,result] += 1
        if result == "retained":
            print("RETAINED", "".join(str(c+1) for c in colors), flush=True)
    print("Geometric checks by number of lengths:",sorted(tallies.items()),flush=True)
    return tallies


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("input",type=Path)
    args.add_argument("--size",type=int,choices=(7,8,9),default=9)
    args.add_argument("--compare",type=Path)
    options = args.parse_args()
    controls()
    classify(options.input,options.size,options.compare)
