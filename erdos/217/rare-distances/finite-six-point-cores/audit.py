"""Independent coordinate elimination, source sign checks, and real completions."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import combinations
import json

from inputs import HERE, Plane, Poly, factors, geometry, hkey, matrix, polynomial, rows
from pilot import METRIC, PALASTI
from rigid import positive_embeddings
from sieve import project, reductions, solve
from extend import R, ZERO, quadratic, reconstruct, search


def source_signs(records):
    totals = Counter()
    for row in records:
        word = row["pattern"]
        D = matrix([int(s)-1 for s in word],6,lex=True)
        if row["e2"]!="ZERODIM":
            assert row["e2"]=="UNRESOLVED" and row["route"]=="E1" and row["e1"]=="F"
            totals["E1 fallback words"] += 1
        for f in row["factors"]:
            q = polynomial(f["q"])
            assert q.leading_coefficient()==1 and q.degree()==f["deg"]
            assert [(v/v.leading_coefficient(),n) for v,n in q.factor()[1]]==[(q,1)]
            z = list(map(polynomial,f["z"]))
            a,c,d = (z[D[i][j]] for i,j in [(0,1),(0,2),(1,2)])
            b = (a+c-d)/2
            determinant = (a*c-b*b)%q
            nr = positive_embeddings(q,Poly([1]))
            assert nr==f["nreal"]
            if nr and a%q and determinant:
                # For every real root, 4 times the indicator of ++ equals
                # (1+sign a)(1+sign determinant).
                s = sum(positive_embeddings(q,g) for g in [a%q,determinant,(a*determinant)%q])-nr
                assert s%2==0
                positive = s//2
            else:
                positive = 0
            assert positive==len(f.get("pd_roots",[]))
            status = ("REALIZED" if positive else
                      "G not positive definite at any real root" if nr else "no real root")
            assert status==f["status"]
            if positive:
                assert [(polynomial(g)-v)%q for g,v in zip(f["G"],[a,b,c])]==[0,0,0]
            totals["positive real embeddings"] += positive
            totals[status] += 1
    return dict(totals)


def elimination(frame,p):
    """Intersect literal quadratic equations by eliminating y or x on their common line."""
    points,z,H = frame.P,frame.z,frame.H
    pairs = list(combinations(range(6),2))
    a,b,c = H
    def norm(x,y):
        return (a*x*x+2*b*x*y+c*y*y)%p
    # The equation is s*Q(x,y)+u*x+v*y+w=0.
    eq = []
    def circle(i,r):
        x,y = points[i]
        return (1,(-2*a*x-2*b*y)%p,(-2*b*x-2*c*y)%p,(norm(x,y)-r)%p)
    for i,j in pairs:
        eq.append(tuple((x-y)%p for x,y in zip(circle(i,0),circle(j,0))))
    for i in range(6):
        eq.extend(circle(i,r) for r in z)
    @lru_cache(None)
    def roots(h):
        r = pow(h,(p+1)//4,p)
        return ((r,0),(-r%p,0)) if r*r%p==h else ((0,r),(0,-r%p))
    @lru_cache(None)
    def inv(x):
        return pow(x,-1,p)
    seen = set()
    occurrences = 0
    for i,j in combinations(range(len(eq)),2):
        if j>=15:
            center = (j-15)//len(z)
            if i<15 and (len(z)!=5 or center in pairs[i]):
                continue
            if i>=15 and (i-15)//len(z)==center:
                continue
        ids = i,j
        seen.add(ids)
        s,u,v,w = eq[i]
        e,f,g,h = eq[j]
        found = set()
        if not e:
            d = (u*g-f*v)%p
            if d:
                found.add(((v*h-w*g)*inv(d)%p,(w*f-u*h)*inv(d)%p,0,0))
        else:
            u,v,w = (u-s*f)%p,(v-s*g)%p,(w-s*h)%p
            # Make x or y the free parameter. This choice differs from
            # intersecting the circle with a perpendicular chord direction.
            if v:
                x,y,dx,dy = 0,-w*inv(v)%p,1,-u*inv(v)%p
            else:
                x,y,dx,dy = -w*inv(u)%p,0,0,1
            A = norm(dx,dy)
            B = (2*((a*x+b*y)*dx+(b*x+c*y)*dy)+f*dx+g*dy)%p
            C = (norm(x,y)+f*x+g*y+h)%p
            disc = (B*B-4*A*C)%p
            for re,im in roots(disc):
                tr,ti = (re-B)*inv(2*A%p)%p,im*inv(2*A%p)%p
                found.add(((x+dx*tr)%p,(y+dy*tr)%p,dx*ti%p,dy*ti%p))
        main = frame.make(ids)
        expected = set() if main is None else {project(main,t,p) for t in roots(main[2])}
        assert found==expected,(ids,found,expected)
        occurrences += len(found)
    assert seen==set(frame.ids())
    return len(seen),occurrences


def audit_case(item):
    w,index,f,p,root = item
    plane,points,z = geometry(w,f)
    for prime,r,frame in reductions(plane,points,z,p):
        assert prime==p
        if r==root:
            return elimination(frame,p)
    raise AssertionError("saved reduction missing")


def real_finish(records,saved,extra_words=()):
    by_case = {(r[0],r[1]):r for r in saved}
    outcomes = []
    for w,i,f in factors(records):
        if not by_case[w,i][-1] and w not in extra_words:
            continue
        assert len(set(w))==6 and f["deg"]<=2
        q = polynomial(f["q"])
        D = matrix([int(c)-1 for c in w],6,lex=True)
        for t in quadratic(q[2],q[1],q[0]):
            def value(pol):
                answer = ZERO
                for c in reversed(pol.coeffs()):
                    answer = answer*t+R(c)
                return answer
            z = [value(polynomial(s)) for s in f["z"]]
            a,c = z[D[0][1]],z[D[0][2]]
            b = (a+c-z[D[1][2]])/2
            if not R.gt(a,ZERO) or not R.gt(a*c-b*b,ZERO):
                continue
            # Reconstruct from the distance word. The finite-field candidate
            # coordinates, saved number-field points and seven quartets are unused.
            P,H = reconstruct(D,z)
            pool,hits = search(P,H)
            assert not hits,(w,i,repr(t),hits)
            print("Real four-addition search",w,i,repr(t),"eligible",len(pool),"ten-point hits",len(hits),flush=True)
            outcomes.append((w,i,len(pool)))
    return outcomes


def palasti():
    plane = Plane(tuple(Poly([n]) for n in METRIC),Poly([0,1]))
    points = [tuple(Poly([n]) for n in pt) for pt in PALASTI]
    census = Counter()
    for six in combinations(range(8),6):
        P = [points[i] for i in six]
        old = {hkey(v):v for x,y in combinations(P,2) for v in [plane.distance(x,y)]}
        p,_,pool,_,_,hits,_ = solve(plane,P,list(old.values()),cap=7,size=2)
        wanted = {(*PALASTI[i],0,0) for i in range(8) if i not in six}
        assert any({pool[j][0] for j in pair}==wanted for pair in hits)
        census[len(old)] += 1
    assert plane.general(points) and sorted(Counter(hkey(plane.distance(x,y))
        for x,y in combinations(points,2)).values())==list(range(1,8))
    assert census=={5:4,6:11,7:13}
    print("Palasti recovered both omitted points on all 28 six-subsets:",dict(sorted(census.items())),flush=True)


def main():
    records = rows()
    saved = [json.loads(s) for s in (HERE/"factors.jsonl").read_text().splitlines()]
    print("Source reconstruction check:",source_signs(records),flush=True)
    work = []
    for (w,i,f),r in zip(factors(records),saved,strict=True):
        assert (w,i)==tuple(r[:2])
        work.append((w,i,f,*r[2:4]))
    with ProcessPoolExecutor(max_workers=4) as workers:
        all_counts = list(workers.map(audit_case,work,chunksize=10))
    print("Independent coordinate elimination: factors, templates, individual roots",
          len(all_counts),*map(sum,zip(*all_counts)),flush=True)
    palasti()
    outcomes = real_finish(records,saved)
    assert sorted(s for _,_,s in outcomes)==[31,35,35,42,42,57,61]


if __name__=="__main__":
    main()
