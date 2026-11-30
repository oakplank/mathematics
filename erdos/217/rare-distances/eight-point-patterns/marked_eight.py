"""Resolve the surviving eight-point cases after removing two matched pairs."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import argparse
import sys

from marked_geometry import geometry, matrix, read_classes
from relations import palette, reduced_kernel
from flint import fmpq_mat
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent / "six-distance-cores"))
from rigid import ONE, ZERO, Poly, hkey, reconstruct


def completions(plane, points, independent=False):
    from checks import chord_candidates
    base = [plane.distance(p,q) for p,q in combinations(points,2)]
    labels = list({hkey(s):s for s in base}.values())
    def fits(lengths):
        counts = sorted(Counter(map(hkey,lengths)).values(),reverse=True)
        return len(counts)<=9 and all(v<=9-i for i,v in enumerate(counts))
    source = chord_candidates(plane,points,labels,9) if independent else plane.candidates(points,labels)
    extra = {}
    for point in source:
        key = tuple(map(hkey,point))
        if key in extra:
            continue
        spokes = [plane.distance(point,p) for p in points]
        if all(spokes) and fits(base+spokes) and plane.general([*points,point]):
            extra[key] = (point,spokes)
    pairs = []
    for (u,s),(v,t) in combinations(extra.values(),2):
        lengths = base+s+t+[plane.distance(u,v)]
        if fits(lengths) and plane.general([*points,u,v]):
            assert sorted(Counter(map(hkey,lengths)).values()) == list(range(1,10))
            pairs.append((u,v))
    return set(extra),pairs


def finite(d,k,rows,dim,audit):
    assert dim in (1,2)
    if rows[0,0] != 1:
        return []
    assert d[0][1] == 0
    b = [Poly([rows[j,i] for j in range(dim)]) for i in range(rows.ncols())]
    z = b[:k]
    g = Poly([0,1]) if dim==1 else ZERO
    for i,(a,h,c) in enumerate(palette(k)[0]):
        g = g.gcd(b[i]-z[a]*z[h]*z[c])
    assert g
    outcomes=[]
    for f,_ in g.factor()[1]:
        result = reconstruct(d,[p%f for p in z],f)
        if result is None:
            continue
        plane,P,roots = result
        stars,pairs = completions(plane,P)
        if audit:
            check,p2 = completions(plane,list(reversed(P)),True)
            assert check==stars and len(p2)==len(pairs)
        print("Finite factor",str(f),"real embeddings",roots,"stars",len(stars),"ten-point completions",len(pairs),flush=True)
        if pairs:
            print("WITNESS",f,P,pairs,flush=True)
        assert not pairs
        outcomes.append((str(f),roots,len(stars)))
    return outcomes


def summarize(path, limit, resolve, audit, family_output):
    surviving = []
    for w in sorted(read_classes(path,8)):
        if geometry(w,8)=="retained":
            surviving.append(w)
    hist = Counter()
    shapes = Counter()
    families = []
    for word in surviving[:limit]:
        d = matrix(word,8)
        kernel = reduced_kernel(d)
        rank = kernel.ncols()
        size = len(set(word))
        hist[size,rank] += 1
        print("Kernel",size,rank,"".join(str(c+1) for c in word),flush=True)
        if rank>2:
            families.append("".join(str(c+1) for c in word))
        if rank and resolve:
            rows,dim = fmpq_mat(kernel.transpose()).rref()
            if dim<=2:
                for f,roots,_ in finite(d,size,rows,dim,audit):
                    shapes[size,"factors"]+=1
                    shapes[size,"real tuples"]+=roots
            else:
                pivots=[next(i for i in range(rows.ncols()) if rows[j,i]) for j in range(dim)]
                print("Unresolved pivots",size,dim,[p for p in pivots if p<size],flush=True)
    print("Reduced cubic kernel dimensions:", sorted(hist.items()),flush=True)
    print("Isolated computations:",sorted(shapes.items()),flush=True)
    if family_output:
        family_output.write_text("\n".join(families)+"\n",encoding="ascii")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("--limit",type=int,default=10000)
    parser.add_argument("--resolve",action="store_true")
    parser.add_argument("--audit",action="store_true")
    parser.add_argument("--families-output",type=Path)
    options=parser.parse_args()
    summarize(options.input,options.limit,options.resolve,options.audit,options.families_output)
