"""Reduce the seven-point geometry to exact equations in at most two variables."""
from itertools import combinations
from pathlib import Path
import sys

from relations import decode, palette, reduced_kernel
from flint import fmpq_mat, fmpq_mpoly_ctx

C = fmpq_mpoly_ctx.get(("u", "v"))


def linear_palette(d):
    k=1+max(map(max,d))
    basis=reduced_kernel(d)
    rows,dim=fmpq_mat(basis.transpose()).rref()
    if not dim or rows[0,0]!=1:
        return None
    pivots=[next(i for i in range(rows.ncols()) if rows[j,i]) for j in range(dim)]
    generators=iter(C.gens())
    weights=[C.constant(1)]+[next(generators) if i<k else C.constant(0) for i in pivots[1:]]
    def value(i):
        return sum(rows[j,i]*weights[j] for j in range(dim))
    z=[value(i) for i in range(k)]
    monos=palette(k)[0]
    for j,i in enumerate(pivots):
        a,b,c=monos[i]
        weights[j]=z[a]*z[b]*z[c]
    eq=[value(i)-z[a]*z[b]*z[c] for i,(a,b,c) in enumerate(monos)]
    return z,eq


def cross(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])


def det3(a,b,c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))


def geometry(d,z):
    n=len(d)
    D=[[z[t] if t>=0 else 0 for t in row] for row in d]
    A,B,H=2*D[0][1],D[0][1]+D[0][2]-D[1][2],2*D[0][2]
    delta=A*H-B*B
    P=[(D[0][1]+D[0][i]-D[1][i],D[0][2]+D[0][i]-D[2][i],D[0][i]) for i in range(n)]
    eq=[]
    for i,j in combinations(range(n),2):
        u=P[i][0]-P[j][0]
        v=P[i][1]-P[j][1]
        eq.append(H*u*u-2*B*u*v+A*v*v-2*delta*D[i][j])
    nonzero=[s-t for s,t in combinations(z,2)]
    nonzero.extend(cross(a,b,c) for a,b,c in combinations(P,3))
    for p,*others in combinations(P,4):
        nonzero.append(det3(*[tuple(q[i]-p[i] for i in range(3)) for q in others]))
    return eq,nonzero,[*z,delta]


def analyze(key,n=7):
    d=decode(key,n)
    data=linear_palette(d)
    if data is None:
        return None
    z,eq=data
    metric,nz,pos=geometry(d,z)
    polys=[h for h in eq+metric if h]
    common=C.constant(0)
    for h in polys:
        common=common.gcd(h)
    return z,common,polys,nz,pos


def main():
    for s in Path(sys.argv[1]).read_text().split():
        z,g,eq,nz,pos=analyze(int(s))
        print(s,tuple(str(q) for q in z),str(g),len(eq),sum(q==0 or (g and q%g==0) for q in nz),flush=True)


if __name__=="__main__":
    main()
