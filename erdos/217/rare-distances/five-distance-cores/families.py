"""Exact parameter events for the two flexible five-distance cores."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
import sys

from cores import cross, det3
from relations import decode
from flint import fmpq_poly as Poly

T=Poly([0,1])
ONE=Poly([1])
ZERO=Poly([])
KEYS=(1319956118265775453,1320551212795734636)


def hkey(p):
    return tuple(p.coeffs())


def qnorm(x,y):
    return x*x+x*y+y*y


def core(family):
    if family==0:
        den=T*T-T+1
        u=Poly([3])
        v=den+3*T
        values=[den,u,v,u+v,2*u+2*v-den]
    else:
        den=Poly([3])
        u=(T+1)**2
        v=T*T-T+1
        values=[den,u,v,u+den,2*u-v+2*den]
    d=decode(KEYS[family],7)
    D=[[ZERO if c<0 else values[c] for c in row] for row in d]
    P=[]
    for i in range(7):
        s=den+D[0][i]-D[1][i]
        t=den+D[0][i]-D[2][i]
        P.append((2*s-t,2*t-s))
    lengths=[9*den*z for z in values]
    assert all(qnorm(P[i][0]-P[j][0],P[i][1]-P[j][1])==lengths[d[i][j]]
               for i,j in combinations(range(7),2))
    return P,lengths,d


def difference(p,q):
    x,y=q[0]-p[0],q[1]-p[1]
    return 2*x+y,x+2*y,qnorm(*q)-qnorm(*p)


def add_rhs(line,t):
    a,b,c=line
    return a,b,c+t


def meet(line1,line2):
    a,b,c=line1
    e,f,g=line2
    den=a*f-b*e
    if not den:
        return None
    x,y=c*f-b*g,a*g-c*e
    content=x.gcd(y).gcd(den)
    if content.degree()>0:
        x,y,den=x//content,y//content,den//content
    scale=den.leading_coefficient()
    return x/scale,y/scale,den/scale


def templates(P,L):
    lines={(i,j):difference(P[i],P[j]) for i,j in combinations(range(len(P)),2)}
    for i,j,k in combinations(range(len(P)),3):
        for a,b,c in product(L,repeat=3):
            p=meet(add_rhs(lines[i,j],a-b),add_rhs(lines[i,k],a-c))
            if p:
                yield p,(i,a)
    for l,m in combinations(lines.values(),2):
        p=meet(l,m)
        if p:
            yield p,None


def spokes(p,P):
    x,y,w=p
    return [qnorm(x-w*a,y-w*b) for a,b in P]


def inc_for_star(p,P):
    x,y,w=p
    for a,b in combinations(P,2):
        yield (b[0]-a[0])*(y-w*a[1])-(b[1]-a[1])*(x-w*a[0])
    for a,b,c in combinations(P,3):
        bx,by=b[0]-a[0],b[1]-a[1]
        cx,cy=c[0]-a[0],c[1]-a[1]
        px,py=x-w*a[0],y-w*a[1]
        yield det3((bx,by,qnorm(bx,by)),(cx,cy,qnorm(cx,cy)),(w*px,w*py,qnorm(px,py)))


def core_inc(P,L):
    for a,b,c in combinations(P,3):
        yield cross(a,b,c)
    for a,*rest in combinations(P,4):
        rows=[(b[0]-a[0],b[1]-a[1]) for b in rest]
        yield det3(*[(x,y,qnorm(x,y)) for x,y in rows])
    yield from L
    for a,b in combinations(L,2):
        yield a-b


@lru_cache(maxsize=100_000)
def monic_factors(coeff):
    p=Poly(list(coeff))
    return tuple(hkey(f/f.leading_coefficient()) for f,_ in p.factor()[1])


def factors(p):
    if p.degree()<1:
        return ()
    return monic_factors(hkey(p/p.leading_coefficient()))


def exceptions(S,L):
    answer=set()
    for s in S:
        for l in L:
            answer.update(factors(s-l))
    for a,b in combinations(S,2):
        answer.update(factors(a-b))
    return answer


def valid_star(S,L,base):
    labels=[hkey(x) for x in L]
    if len(set(labels))!=len(labels):
        return False
    counts=Counter(dict(zip(labels,base)))
    counts.update(hkey(x) for x in S)
    return (len(counts)<=8 and all(count<=9-i for i,count in
                                  enumerate(sorted(counts.values(),reverse=True))))


def events(family):
    P,L,d=core(family)
    multiplicity=Counter(d[i][j] for i,j in combinations(range(7),2))
    base=[multiplicity[i] for i in range(5)]
    invalid_core=list(core_inc(P,L))
    assert all(invalid_core) and min(base)>=3
    banned=set().union(*(factors(p) for p in invalid_core))
    generic={}
    special=defaultdict(dict)
    # Multiple triples can give the same point with different circle checks.
    # Once a bisector template has no circle check it covers all other entries.
    catalog={}
    for p,old in templates(P,L):
        key=tuple(hkey(x) for x in p)
        if key not in catalog:
            catalog[key]=(p,set())
        catalog[key][1].add(None if old is None else (old[0],hkey(old[1])))
    for pointkey,(p,req) in catalog.items():
        S=spokes(p,P)
        w2=p[2]**2
        scaled=[w2*x for x in L]
        if not all(S):
            continue
        eq=[] if None in req else [S[i]-w2*Poly(list(x)) for i,x in req]
        fixed=bool(eq) and all(eq)
        if fixed:
            trial=set().union(*(factors(f) for f in eq))
        else:
            trial=exceptions(S,scaled)
        trial-=banned
        inc=None
        if not fixed and valid_star(S,scaled,base):
            inc=list(inc_for_star(p,P))
            if all(inc):
                generic[pointkey]=p
        for h in trial:
            q=Poly(list(h))
            if not (p[2]%q):
                continue
            sv=[x%q for x in S]
            if not all(sv) or not valid_star(sv,[x%q for x in scaled],base):
                continue
            if inc is None:
                inc=list(inc_for_star(p,P))
            if all(x%q for x in inc):
                special[h][pointkey]=p
    return generic,special


def all_distances(P):
    return [qnorm(P[i][0]-P[j][0],P[i][1]-P[j][1])
            for j in range(1,len(P)) for i in range(j)]


def fits(distances,cap=9):
    counts=Counter(hkey(s) for s in distances)
    return len(counts)<=cap and all(n<=cap-i for i,n in enumerate(sorted(counts.values(),reverse=True)))


def pair_counts(S):
    # In the chosen two stars the unique distance is absent. The 36th edge
    # joins the two new points and can have any label.
    return all(S) and len({hkey(s) for s in S[:-1]})<=8 and fits(S)


def pair_frame(P,p,q):
    x,y,a=p
    u,v,b=q
    w=(a*b)//a.gcd(b)
    return [(w*i,w*j) for i,j in P]+[(x*(w//a),y*(w//a)),(u*(w//b),v*(w//b))]


def inverse(p,q):
    g,s,_=p.xgcd(q)
    if not g.is_one():
        raise ValueError("zero denominator in the residue field")
    return s%q


def at_factor(p,q):
    x,y,w=p
    if not w%q:
        return None
    inv=inverse(w,q)
    return (x*inv)%q,(y*inv)%q


def pair_events(family,generic,special):
    P,L,_=core(family)
    exceptions=set(special)
    persistent=[]
    banned={f for p in core_inc(P,L) for f in factors(p)}
    for p,r in combinations(generic.values(),2):
        Q=pair_frame(P,p,r)
        inc=list(core_inc(Q,[]))
        if not all(inc):
            continue
        S=all_distances(Q)
        if pair_counts(S):
            persistent.append(Q)
        seen={hkey(s):s for s in S}
        trial={h for a,b in combinations(seen.values(),2) for h in factors(a-b)}
        for h in trial-exceptions-banned:
            q=Poly(list(h))
            if pair_counts([s%q for s in S]) and all(v%q for v in inc):
                exceptions.add(h)
    isolated=[]
    for h in sorted(exceptions,key=lambda a:(len(a),a)):
        q=Poly(list(h))
        base=[(x%q,y%q) for x,y in P]
        pool={}
        for pt in [*generic.values(),*special.get(h,{}).values()]:
            p=at_factor(pt,q)
            if p:
                pool[tuple(map(hkey,p))]=p
        for p,r in combinations(pool.values(),2):
            Q=[*base,p,r]
            if pair_counts([s%q for s in all_distances(Q)]) and all(v%q for v in core_inc(Q,[])):
                isolated.append((q,Q))
    return persistent,isolated


def prefix(k):
    return 3 if k==9 else (9-k)+4


def target(S):
    return all(S) and sorted(Counter(hkey(s) for s in S).values())==list(range(1,10))


def finish_generic(Q):
    old=all_distances(Q)
    L=list({hkey(s):s for s in old}.values())
    A=Q[:prefix(len(L))]
    hits=[]
    tested=0
    for p,req in templates(A,L):
        x,y,w=p
        w2=w*w
        S=spokes(p,Q)
        if not all(S):
            continue
        scaled=[w2*s for s in old]
        constraint=S[req[0]]-w2*req[1] if req else ZERO
        if constraint:
            trial=factors(constraint)
        else:
            if target(scaled+S) and all(inc_for_star(p,Q)):
                hits.append(("generic",p))
            trial=exceptions(S,[w2*s for s in L])
        for h in trial:
            q=Poly(list(h))
            if not w%q:
                continue
            tested+=1
            if target([s%q for s in scaled+S]):
                if all(s%q for s in core_inc(Q,[])) and all(s%q for s in inc_for_star(p,Q)):
                    hits.append((h,p))
    return tested,hits


def finish_isolated(q,Q):
    old=[s%q for s in all_distances(Q)]
    L=list({hkey(s):s for s in old}.values())
    A=Q[:prefix(len(L))]
    lines={(i,j):difference(A[i],A[j]) for i,j in combinations(range(len(A)),2)}
    def candidates():
        # The two line normals do not depend on the assigned radii.
        for i,j,k in combinations(range(len(A)),3):
            a,b,c=lines[i,j]
            e,f,g=lines[i,k]
            inv=inverse((a*f-b*e)%q,q)
            for sp in L:
                for sq in L:
                    h=c+sp-sq
                    for sr in L:
                        t=g+sp-sr
                        x=((h*f-b*t)*inv)%q
                        y=((a*t-h*e)*inv)%q
                        if not (qnorm(x-A[i][0],y-A[i][1])-sp)%q:
                            yield x,y
        for (a,b,c),(e,f,g) in combinations(lines.values(),2):
            den=(a*f-b*e)%q
            if den:
                inv=inverse(den,q)
                yield ((c*f-b*g)*inv)%q,((a*g-c*e)*inv)%q
    seen=set()
    hits=[]
    for x,y in candidates():
        key=(hkey(x),hkey(y))
        if key in seen:
            continue
        seen.add(key)
        S=[qnorm(x-a,y-b)%q for a,b in Q]
        if target(old+S) and all(h%q for h in inc_for_star((x,y,ONE),Q)):
            hits.append((q,key))
    return len(seen),hits


if __name__=="__main__":
    family=int(sys.argv[1])
    generic,special=events(family)
    print("family",family,"generic stars",len(generic),"exceptional factors",len(special))
    print("degrees",sorted(Counter(len(h)-1 for h in special).items()))
    print("star template counts",sorted(Counter(len(points) for points in special.values()).items()))
    persistent,isolated=pair_events(family,generic,special)
    print("generic nine-point sets",len(persistent),"isolated nine-point tests",len(isolated))
    print("distinct exceptional factors with pairs",len({hkey(q) for q,Q in isolated}))
    print("old distance counts",sorted(Counter(len({hkey(s%q) for s in all_distances(Q)})
                                               for q,Q in isolated).items()))
    checks,hits=0,[]
    for Q in persistent:
        checked,results=finish_generic(Q)
        checks+=checked
        hits.extend(results)
    print("generic nine-point parameter-factor visits",checks,"hits",hits,flush=True)
    if hits:
        raise RuntimeError("inspect ten-point models")
    reverse_checks=0
    for Q in persistent:
        checked,results=finish_generic(list(reversed(Q)))
        reverse_checks+=checked
        if results:
            raise RuntimeError(("reverse anchor check",results))
    print("reversed anchor parameter-factor visits",reverse_checks,"hits 0",flush=True)
    checks=0
    for q,Q in isolated:
        checked,results=finish_isolated(q,Q)
        checks+=checked
        hits.extend(results)
    print("isolated nine-point candidates for the last point",checks,"hits",hits,flush=True)
    if hits:
        raise RuntimeError("inspect ten-point models")
