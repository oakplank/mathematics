"""Exact division of homogeneous Gram relations by nonzero distance factors."""
from __future__ import annotations

import argparse
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
from flint import fmpz_mat


def decode(key, n):
    matrix = [[-1]*n for _ in range(n)]
    for j in reversed(range(1,n)):
        for i in reversed(range(j)):
            matrix[i][j] = matrix[j][i] = (key & 7) - 1
            key >>= 3
    return matrix


@lru_cache(None)
def determinants(n):
    """Expand uncolored Gram minors on formal edges in an independent order."""
    edges = list(combinations(range(n), 2))
    def entry(a, b):
        result = [(edges.index((0,a)),1), (edges.index((0,b)),1)]
        if a != b:
            result.append((edges.index(tuple(sorted((a,b)))),-1))
        return result
    all_minors = []
    triples = list(combinations(range(1,n), 3))
    for rows, cols in combinations_with_replacement(triples, 2):
        terms = {}
        for perm in permutations(cols):
            sign = (-1)**sum(a>b for a,b in combinations(perm,2))
            for ((a,s),(b,t),(c,u)) in product(*(entry(i,j) for i,j in zip(rows,perm))):
                term = tuple(sorted((a,b,c)))
                terms[term] = terms.get(term,0) + sign*s*t*u
        all_minors.append([(a,b,c,v) for (a,b,c),v in terms.items() if v])
    return all_minors


def kernel(matrix):
    full, dim = matrix.nullspace()
    return fmpz_mat(matrix.ncols(), dim,
                    [full[i,j] for i in range(matrix.ncols()) for j in range(dim)])


@lru_cache(None)
def palette(k):
    labels = range(k)
    monos = list(combinations_with_replacement(labels,3))
    index = {m:i for i,m in enumerate(monos)}
    pairs = list(combinations_with_replacement(labels,2))
    lookup = [[[index[tuple(sorted((i,j,h)))] for h in labels] for j in labels] for i in labels]
    # Each row gives the coefficients of a quadratic monomial times x_i.
    mult = []
    for i in labels:
        a = fmpz_mat(len(pairs),len(monos))
        for t,(j,h) in enumerate(pairs):
            a[t,lookup[i][j][h]] = 1
        mult.append(a)
    factors = [*mult, *(mult[i]-mult[j] for i,j in combinations(labels,2))]
    return monos,lookup,mult,factors


def relations(d):
    n=len(d)
    k=1+max(map(max,d))
    monos,lookup,_,_=palette(k)
    colors=[d[i][j] for i,j in combinations(range(n),2)]
    result=[]
    for minor in determinants(n):
        row=[0]*len(monos)
        for a,b,c,value in minor:
            row[lookup[colors[a]][colors[b]][colors[c]]] += value
        result.append(row)
    # Each parallelogram or equilateral centroid gives an affine identity.
    affine=set()
    for group in combinations(range(n),4):
        for a,b,c,e in permutations(group):
            if a<b and c<e and a<c and d[a][c]==d[b][e] and d[a][e]==d[b][c]:
                affine.add(tuple((i in (a,b))-(i in (c,e)) for i in range(n)))
            if a<b<c and d[a][b]==d[a][c]==d[b][c] and d[e][a]==d[e][b]==d[e][c]:
                affine.add(tuple((i in (a,b,c))-3*(i==e) for i in range(n)))
    for coef in affine:
        for j in range(1,n):
            lin=[0]*k
            for i,v in enumerate(coef):
                if i!=j: lin[d[i][j]] += v
                if i!=0: lin[d[i][0]] -= v
            if not any(lin):
                continue
            for a,b in combinations_with_replacement(range(k),2):
                row=[0]*len(monos)
                for c,v in enumerate(lin):
                    row[lookup[a][b][c]]+=v
                result.append(row)
    return fmpz_mat(result)


def reduced_kernel(d):
    k=1+max(map(max,d))
    _,_,mult,factors=palette(k)
    basis=kernel(relations(d))
    while basis.ncols():
        initial_dim=basis.ncols()
        for f in factors:
            # Any quadratic q with q*f=0 on every surviving evaluation
            # must vanish at a real core, since f is nonzero there.
            products=f*basis
            if products.is_zero():
                return fmpz_mat(basis.nrows(),0)
            annihilator=kernel(products.transpose()).transpose()
            if not annihilator.nrows():
                continue
            blocks=[annihilator*m*basis for m in mult]
            if all(b.is_zero() for b in blocks):
                continue
            stacked=fmpz_mat(sum(b.nrows() for b in blocks),basis.ncols(),
                             [x for b in blocks for x in b.entries()])
            basis=basis*kernel(stacked)
            if not basis.ncols():
                break
        if basis.ncols()==initial_dim:
            return basis
    return basis


def main():
    p=argparse.ArgumentParser()
    p.add_argument("n",type=int)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    results={}
    with args.output.open("w") as out:
        for key in args.source.read_text().split():
            d=decode(int(key),args.n)
            dim=reduced_kernel(d).ncols()
            if dim:
                print(key,file=out)
            category=(1+max(map(max,d)),dim)
            results[category]=results.get(category,0)+1
    print("Classes by (labels, surviving cubic dimension)",sorted(results.items()))


if __name__=="__main__":
    main()
