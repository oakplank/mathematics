"""Independent star search from a triangle Gram matrix in squared distances."""
from itertools import product
from points import ROWS,SUPPORTS,dist,sub


class Triangle:
    def __init__(self,c,s):
        # Start at the last center. Use the first and penultimate centers as
        # basis vectors. All coefficients below come from squared distances.
        i,j,k,l=s[3],s[0],s[2],s[1]
        self.c,self.s,self.indices=c,s,(i,j,k,l)
        o,p,q,t=(c[h] for h in (i,j,k,l))
        self.X,self.Y,self.T=dist(o,p),dist(o,q),dist(o,t)
        self.Z=self.X+self.Y-dist(p,q)
        self.U=self.T+self.X-dist(t,p)
        self.V=self.T+self.Y-dist(t,q)
        self.D=4*self.X*self.Y-self.Z*self.Z

    def residual(self,L,r):
        a,b,c,d=r[3],r[0],r[2],r[1]
        u,v=self.X+L[a]-L[b],self.Y+L[a]-L[c]
        h,k=2*self.Y*u-self.Z*v,2*self.X*v-self.Z*u
        return (self.Y*u*u-self.Z*u*v+self.X*v*v-self.D*L[a],
                self.U*h+self.V*k-self.D*(self.T+L[a]-L[d]))

    def rows(self,L,coordinates):
        s=self.s
        i,j,k,l=self.indices
        for a,b,c in product(range(6),repeat=3):
            u,v=self.X+L[a]-L[b],self.Y+L[a]-L[c]
            if not (self.Y*u*u-self.Z*u*v+self.X*v*v-self.D*L[a]).contains(0):
                continue
            h,z=2*self.Y*u-self.Z*v,2*self.X*v-self.Z*u
            rhs=self.U*h+self.V*z
            for d in range(6):
                r=(b,d,c,a)
                if r not in ROWS[s] or not (rhs-self.D*(self.T+L[a]-L[d])).contains(0):
                    continue
                p=None
                if coordinates:
                    o=self.c[i]
                    n,m=sub(self.c[j],o),sub(self.c[k],o)
                    p=tuple(o[t]+(n[t]*h+m[t]*z)/self.D for t in (0,1))
                yield r,p


def masks(core,L):
    return {s for s in SUPPORTS if next(Triangle(core,s).rows(L,False),None) is not None}


def stars(core,L):
    return {(s,r):p for s in SUPPORTS for r,p in Triangle(core,s).rows(L,True)}
