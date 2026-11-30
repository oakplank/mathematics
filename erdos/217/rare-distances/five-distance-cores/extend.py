"""Exact planar additions to a fixed core, in the field of real algebraic numbers."""
from collections import Counter
from functools import cmp_to_key
from itertools import combinations, permutations, product
from pathlib import Path
import sys

from cores import analyze, cross, det3
from relations import decode
from flint.types._gr import gr_real_qqbar_ctx

R=gr_real_qqbar_ctx.new()
ZERO=R(0)


def value(p,u,v):
    return sum((R(q)*u**a*v**b for (a,b),q in p.to_dict().items()),ZERO)


def quadratic(a,b,c):
    a,b,c=R(a),R(b),R(c)
    if not a:
        return [] if not b else [-c/b]
    disc=b*b-4*a*c
    if R.lt(disc,ZERO):
        return []
    root=disc.sqrt()
    return [(-b+root)/(2*a)]+([(-b-root)/(2*a)] if root else [])


def finite_palettes(key):
    z,g,eq,nz,pos=analyze(key)
    if any(h.degrees()[1]>0 for h in z):
        return None
    if not g:
        assert all(h.is_constant() for h in z) and not eq
        roots=[ZERO]
    else:
        assert g.degrees()[0]<=2 and g.degrees()[1]<=0
        coeff=g.to_dict()
        roots=quadratic(*(coeff.get((i,0),0) for i in (2,1,0)))
    answer=[]
    for u in roots:
        if (all(not value(h,u,ZERO) for h in eq) and all(value(h,u,ZERO) for h in nz)
                and all(R.gt(value(h,u,ZERO),ZERO) for h in pos)):
            answer.append([value(h,u,ZERO) for h in z])
    return answer


def subtract(p,q):
    return (p[0]-q[0],p[1]-q[1])


def dot(p,q,H):
    a,b,c=H
    return p[0]*(a*q[0]+b*q[1])+p[1]*(b*q[0]+c*q[1])


def distance(p,q,H):
    v=subtract(p,q)
    return dot(v,v,H)


def reconstruct(d,z):
    D=[[z[c] if c>=0 else ZERO for c in row] for row in d]
    a,c=D[0][1],D[0][2]
    b=(a+c-D[1][2])/2
    den=2*(a*c-b*b)
    P=[]
    for i in range(len(d)):
        s=a+D[0][i]-D[1][i]
        t=c+D[0][i]-D[2][i]
        P.append(((c*s-b*t)/den,(a*t-b*s)/den))
    H=(a,b,c)
    assert R.gt(a,ZERO) and R.gt(den,ZERO)
    assert all(distance(P[i],P[j],H)==D[i][j] for i,j in combinations(range(len(d)),2))
    assert gp(P,H)
    return P,H


def gp(P,H):
    if any(not cross(*t) for t in combinations(P,3)):
        return False
    for p,*other in combinations(P,4):
        diffs=[subtract(q,p) for q in other]
        if not det3(*[(x,y,dot((x,y),(x,y),H)) for x,y in diffs]):
            return False
    return True


class Values:
    def __init__(self):
        self.buckets={}
        self.values=[]

    def add(self,x):
        # Equal numbers share a bucket. Exact equality decides every collision.
        bucket=repr(R.floor(64*x))
        items=self.buckets.setdefault(bucket,[])
        for i in items:
            if self.values[i]==x:
                return i
        i=len(self.values)
        self.values.append(x)
        items.append(i)
        return i


def candidates(P,H,old):
    a,b,c=H
    determinant=a*c-b*b
    bisectors=[]
    norms=[dot(p,p,H) for p in P]
    for i,j in combinations(range(len(P)),2):
        p,q=P[i],P[j]
        x,y=subtract(q,p)
        s,t=a*x+b*y,b*x+c*y
        bisectors.append((2*s,2*t,norms[j]-norms[i]))
        length=x*s+y*t
        for e,f in product(old,repeat=2):
            frac=(length+e-f)/(2*length)
            h2=(e/length-frac*frac)/determinant
            if R.le(h2,ZERO):
                continue  # No intersection or collinear with the two centers.
            h=h2.sqrt()
            base=(p[0]+frac*x,p[1]+frac*y)
            for sign in (1,-1):
                yield base[0]-sign*h*t,base[1]+sign*h*s
    for (a,b,e),(c,d,f) in combinations(bisectors,2):
        den=a*d-b*c
        if den:
            yield (e*d-b*f)/den,(a*f-e*c)/den


def fits(counts,cap):
    return len(counts)<=cap and all(n<=cap-i for i,n in enumerate(sorted(counts.values(),reverse=True)))


def search(P,H,target=10):
    cap=target-1
    assert len(P)>=3 and gp(P,H)
    numbers=Values()
    base=Counter(numbers.add(distance(p,q,H)) for p,q in combinations(P,2))
    assert len(P)-1 >= cap-len(base)+2  # With <=1 old spoke, two repetitions are forced.
    old=numbers.values[:]
    extras=[]
    stars=[]
    seen=set()
    for p in candidates(P,H,old):
        distances=[distance(p,q,H) for q in P]
        if any(not d for d in distances):
            continue
        # Three noncollinear labeled centers determine p uniquely.
        ids=tuple(numbers.add(d) for d in distances)
        if ids[:3] in seen:
            continue
        seen.add(ids[:3])
        counts=Counter(ids)
        if fits(base+counts,cap) and gp([*P,p],H):
            extras.append(p)
            stars.append(counts)
    links={(i,j):numbers.add(distance(extras[i],extras[j],H))
           for i,j in combinations(range(len(extras)),2)}
    answers=[]
    def extend(chosen,counts,start):
        if len(P)+len(chosen)==target:
            full=[*P,*(extras[i] for i in chosen)]
            assert sorted(counts.values())==list(range(1,target))
            if gp(full,H):
                answers.append(chosen)
            return
        for j in range(start,len(extras)):
            after=counts+stars[j]
            after.update(links[i,j] for i in chosen)
            if fits(after,cap):
                extend(chosen+[j],after,j+1)
    extend([],base,0)
    return extras,answers


def main():
    patterns=tuples=classes=0
    for line in Path(sys.argv[1]).read_text().split():
        key=int(line)
        palettes=finite_palettes(key)
        if palettes is None:
            print(key,"curve",flush=True)
            continue
        labels=Values()
        shapes=set()
        d=decode(key,7)
        for z in palettes:
            P,H=reconstruct(d,z)
            points,hits=search(P,H)
            print(key, [repr(t) for t in z],len(points),hits,flush=True)
            if hits:
                raise RuntimeError(("real ten-point witness",key,hits))
            order=sorted(range(5),key=cmp_to_key(lambda i,j:R.cmp(z[i],z[j])))
            ranks={a:i for i,a in enumerate(order)}
            ratios=tuple(labels.add(z[i]/z[order[0]]) for i in order)
            best=min(bytes(ranks[d[p[i]][p[j]]] for i,j in combinations(range(7),2))
                     for p in permutations(range(7)))
            shapes.add((ratios,best))
        patterns+=bool(palettes)
        tuples+=len(palettes)
        classes+=len(shapes)
        if not palettes:
            print(key,"no real general-position core",flush=True)
    print("Rigid patterns, normalized tuples, similarity classes:",patterns,tuples,classes)
    assert (patterns,tuples,classes)==(8,15,14)


if __name__=="__main__":
    main()
