"""Recover an exact univariate representation for a pair of algebraic roots."""
from functools import lru_cache
from flint import arb,ctx,fmpq_poly,fmpz_mat
from points import roots


def horner(coeffs,x):
    out=0*x
    for c in reversed(coeffs):
        out=out*x+c
    return out


def compose_mod(f,x,m):
    out=fmpq_poly()
    for c in reversed(f):
        out=(out*x+c)%m
    return out


@lru_cache(maxsize=3000)
def representation(f,i,g,j):
    n=len(f)-1
    e=len(g)-1
    if n%e:
        return None
    F=fmpq_poly(list(f))
    if e==1:
        return fmpq_poly([-g[0]])/g[1]
    for scale in (96,256,640,1536,3072):
        with ctx.workprec(scale+150):
            a,b=roots(f)[i],roots(g)[j]
            powers=[arb(1)]
            for k in range(1,n):
                powers.append(powers[-1]*a)
            values=powers+[b]
            units=1<<scale
            integers=[int((v*units).mid().floor().unique_fmpz()) for v in values]
            lattice=fmpz_mat([[int(k==l) for l in range(n+1)]+[z] for k,z in enumerate(integers)])
            reduced=lattice.lll()
            for k in range(n+1):
                den=int(reduced[k,n])
                if not den:
                    continue
                p=fmpq_poly([-int(reduced[k,t]) for t in range(n)])/den
                if not horner(p.coeffs(),a).overlaps(b):
                    continue
                if compose_mod(g,p,F):
                    continue
                # The candidate has minimal polynomial G and is real. Find
                # its actual root by excluding every other real embedding.
                matches=[l for l,t in enumerate(roots(g)) if horner(p.coeffs(),a).overlaps(t)]
                if matches==[j]:
                    return p
    return None


class SingleField:
    def __init__(self,f,i,a,b):
        self.f,self.i=f,i
        self.F=fmpq_poly(list(f))
        self.a,self.b=a,b
        self.zero_value=fmpq_poly()
        self.unit=fmpq_poly([1])

    def reduce(self,h):
        return h%self.F

    def from_chart(self,h):
        du,dv=map(int,h.degrees())
        if du<0 or dv<0:
            return self.zero_value
        aa,bb=[self.unit],[self.unit]
        for i in range(du):
            aa.append(self.reduce(aa[-1]*self.a))
        for i in range(dv):
            bb.append(self.reduce(bb[-1]*self.b))
        out=self.zero_value
        for (i,j),c in h.terms():
            out+=c*self.reduce(aa[int(i)]*bb[int(j)])
        return out

    def approx(self,h):
        return horner(h.coeffs(),roots(self.f)[self.i])

    def zero(self,h):
        return not h


def single_field(f,i,g,j):
    z=fmpq_poly([0,1])
    for swap in (False,True):
        F,I,G,J=(g,j,f,i) if swap else (f,i,g,j)
        if len(F)<len(G):
            continue
        poly=representation(tuple(F),I,tuple(G),J)
        if poly is not None:
            x=z%fmpq_poly(list(F))
            a,b=(poly,x) if swap else (x,poly)
            return SingleField(tuple(F),I,a,b)
