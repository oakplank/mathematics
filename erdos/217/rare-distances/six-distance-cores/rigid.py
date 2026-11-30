"""Certify the isolated seven-point shapes and all of their ten-point extensions."""
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
import sys

from overlap import PREVIOUS, word
sys.path.insert(0, str(PREVIOUS))
from relations import decode, palette, reduced_kernel
from cores import cross, det3
from flint import fmpq, fmpq_mat, fmpq_poly as Poly
from families import hkey, inverse

ONE = Poly([1])
ZERO = Poly([])


def finite_palettes(rows, dim):
    """For every realization, express its labels in one root of a degree-dim polynomial."""
    monos = palette(6)[0]
    pivots = [next(i for i in range(rows.ncols()) if rows[j,i]) for j in range(dim)]
    assert pivots[0] == 0 and all(monos[i][0] == 0 for i in pivots)
    indices = {m:i for i,m in enumerate(monos)}
    # Normalize z_0=1. Removing one factor z_0 makes room for multiplication.
    mult = []
    for label in range(6):
        columns = [indices[tuple(sorted((*monos[p][1:], label)))] for p in pivots]
        mult.append(fmpq_mat([[rows[j,c] for j in range(dim)] for c in columns]))
    for coefficients in [(0,1,0,0,0,0), *(tuple(n**j for j in range(6)) for n in range(1,13))]:
        matrix = fmpq_mat(dim,dim)
        for c,m in zip(coefficients,mult):
            matrix += c*m
        v = fmpq_mat([[1]+[0]*(dim-1)])
        powers = [v.entries()]
        for _ in range(1,dim):
            v = v*matrix
            powers.append(v.entries())
        powers = fmpq_mat(powers)
        if not powers.det():
            continue
        inverse_powers = powers.inv()
        z = []
        for label in range(6):
            row = fmpq_mat([[rows[j,label] for j in range(dim)]])
            z.append(Poly((row*inverse_powers).entries()))
        for f,_ in matrix.charpoly().factor()[1]:
            assert not (sum((c*p for c,p in zip(coefficients,z)),ZERO)-Poly([0,1])) % f
            yield f, [p % f for p in z]
        return
    raise ValueError("failed to find a cyclic linear form")


def sturm(p):
    if p.degree() < 1:
        return [p]
    seq = [p,p.derivative()]
    while True:
        rem = -(seq[-2] % seq[-1])
        if not rem:
            return seq
        seq.append(rem)


def variations(seq,x):
    values = [p(x) for p in seq]
    signs = [v > 0 for v in values if v]
    return sum(a!=b for a,b in zip(signs,signs[1:]))


def positive_embeddings(f, q):
    """Count the real roots of f with q>0, by exact rational Sturm tests."""
    if not q:
        return 0
    if f.degree() == 1:
        return int(q(-f[0]/f[1])>0)
    fs, qs = sturm(f), sturm(q)
    bound = 2+max(int(abs(c/p.leading_coefficient())) for p in (f,q) for c in p.coeffs())
    def count(a,b):
        n = variations(fs,a)-variations(fs,b)
        if not n:
            return 0
        if variations(qs,a) == variations(qs,b):
            return n if q((a+b)/2)>0 else 0
        mid = (a+b)/2
        while not q(mid) or not f(mid):
            mid = (a+mid)/2
        return count(a,mid)+count(mid,b)
    return count(fmpq(-bound),fmpq(bound))


class Plane:
    def __init__(self, metric, modulus):
        self.a,self.b,self.c = metric
        self.f = modulus

    def distance(self,p,q):
        x,y = p[0]-q[0],p[1]-q[1]
        return (x*(self.a*x+self.b*y)+y*(self.b*x+self.c*y)) % self.f

    def general(self, points):
        if any(not cross(a,b,c) % self.f for a,b,c in combinations(points,3)):
            return False
        for p,*rest in combinations(points,4):
            lifted = [(q[0]-p[0],q[1]-p[1],self.distance(q,p)) for q in rest]
            if not det3(*lifted) % self.f:
                return False
        return True

    def candidates(self,P,old):
        norms = [self.distance(p,(ZERO,ZERO)) for p in P]
        lines = {}
        for i,j in combinations(range(len(P)),2):
            x,y = P[j][0]-P[i][0],P[j][1]-P[i][1]
            lines[i,j] = (2*(self.a*x+self.b*y)%self.f,
                          2*(self.b*x+self.c*y)%self.f, norms[j]-norms[i])
        for i,j,k in combinations(range(len(P)),3):
            a,b,c = lines[i,j]
            e,g,h = lines[i,k]
            den = inverse((a*g-b*e)%self.f,self.f)
            for s in old:
                for t in old:
                    left = c+s-t
                    for u in old:
                        right = h+s-u
                        p = ((left*g-b*right)*den%self.f,(a*right-left*e)*den%self.f)
                        if self.distance(p,P[i]) == s:
                            yield p
        for (a,b,c),(e,g,h) in combinations(lines.values(),2):
            det = (a*g-b*e)%self.f
            if det:
                inv = inverse(det,self.f)
                yield (c*g-b*h)*inv%self.f,(a*h-c*e)*inv%self.f

    def search(self,P,cap=9):
        ids = {}
        def label(v):
            return ids.setdefault(hkey(v),len(ids))
        base = Counter(label(self.distance(p,q)) for p,q in combinations(P,2))
        def fits(counts):
            return len(counts)<=cap and all(n<=cap-i for i,n in enumerate(sorted(counts.values(),reverse=True)))
        if not fits(base):
            return [],0,[]
        old = [Poly(list(v)) for v in ids]
        assert len(P) >= (cap-len(old))+4
        unique = {}
        for p in self.candidates(P,old):
            unique[tuple(map(hkey,p))] = p
        pool,stars = [],[]
        for p in unique.values():
            values = [self.distance(p,q) for q in P]
            if all(values):
                star = Counter(label(x) for x in values)
                if fits(base+star) and self.general([*P,p]):
                    pool.append(p)
                    stars.append(star)
        links = {e:label(self.distance(pool[e[0]],pool[e[1]])) for e in combinations(range(len(pool)),2)}
        pairs = {}
        for (i,j),k in links.items():
            counts = base+stars[i]+stars[j]
            counts[k] += 1
            if fits(counts):
                pairs[i,j] = counts
        hits = []
        for (i,j),counts in pairs.items():
            for k in range(j+1,len(stars)):
                if (i,k) not in pairs or (j,k) not in pairs:
                    continue
                full = counts + stars[k]
                full.update((links[i,k],links[j,k]))
                if fits(full) and self.general([*P,pool[i],pool[j],pool[k]]):
                    hits.append((i,j,k))
        return pool,len(pairs),hits


def reconstruct(d,z,f):
    if not all(z) or len(set(map(hkey,z)))!=len(z):
        return None
    D = [[ZERO if c<0 else z[c] for c in row] for row in d]
    a,c = D[0][1],D[0][2]
    assert a == 1
    b = (a+c-D[1][2])/2
    det = (a*c-b*b)%f
    real = positive_embeddings(f,det)
    if not real:
        return None
    inv = inverse(2*det,f)
    P = []
    for i in range(len(d)):
        s,t = a+D[0][i]-D[1][i], c+D[0][i]-D[2][i]
        P.append(((c*s-b*t)*inv%f,(a*t-b*s)*inv%f))
    plane = Plane((a,b,c),f)
    if any(plane.distance(P[i],P[j]) != D[i][j] for i,j in combinations(range(len(P)),2)):
        return None
    if not plane.general(P):
        return None
    return plane,P,real


def label_symmetries(d):
    identity = tuple(range(len(d)))
    base = word(d,identity)
    edges = list(combinations(identity,2))
    maps = set()
    for p in permutations(identity):
        if word(d,p) == base:
            renaming = {d[i][j]:d[p[i]][p[j]] for i,j in edges}
            maps.add(tuple(renaming[i] for i in range(len(renaming))))
    return len(maps)


def solve(keys, conic_keys, audit=None, certificate=None):
    dimensions, verdicts, stats = Counter(),Counter(),Counter()
    seen_curves = set()
    for key in keys:
        d = decode(key,7)
        K = reduced_kernel(d)
        rows,dim = fmpq_mat(K.transpose()).rref()
        dimensions[dim] += 1
        if dim == 0 or rows[0,0]!=1:
            continue
        if key in conic_keys:
            assert dim == 7
            seen_curves.add(key)
            continue
        assert 1 <= dim <= 4
        for f,z in finite_palettes(rows,dim):
            stats["irreducible factors"] += 1
            data = reconstruct(d,z,f)
            item = {"pattern":str(key),"minimal_polynomial":list(map(str,f.coeffs())),
                    "squared_lengths":[list(map(str,q.coeffs())) for q in z],"real_tuples":0}
            if certificate is not None:
                certificate.append(item)
            if data is None:
                continue
            plane,P,real = data
            extras,pairs,hits = plane.search(P)
            item.update(real_tuples=real,stars=len(extras),pairs=pairs,completions=len(hits))
            if hits:
                raise AssertionError(("ten-point witness",key,f,z,hits))
            if audit:
                audit(key,plane,P,extras,pairs)
            stats["realizable pattern-factors"] += 1
            stats["real normalized tuples"] += real
            stats["eligible single stars over factors"] += len(extras)
            stats["multiplicity-compatible pairs over factors"] += pairs
            verdicts[key] += real
    assert seen_curves == set(conic_keys)
    stats["realizable isolated patterns"] = len(verdicts)
    for key,n in verdicts.items():
        group = label_symmetries(decode(key,7))
        assert n % group == 0
        stats["isolated similarity classes"] += n//group
    print("Cubic dimensions:",sorted(dimensions.items()),flush=True)
    print("Isolated classes:",dict(sorted(stats.items())),flush=True)
    return dimensions,stats


if __name__ == "__main__":
    solve(list(map(int,Path(sys.argv[1]).read_text().split())),
          set(map(int,Path(sys.argv[2]).read_text().split())))
