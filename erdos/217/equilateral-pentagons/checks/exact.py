"""Zero tests at specified pairs of real algebraic roots, including both closing sheets."""
from functools import lru_cache
from flint import arb, ctx, fmpq_poly, fmpq_mpoly_ctx
from points import roots
from numberfield import single_field
from project import chart
from pentagon_ambiguity import add, sub

Q = fmpq_mpoly_ctx.get(("a","b"),"lex")
A,B=Q.gens()
ZERO, ONE=Q.constant(0), Q.constant(1)


def evaluate(coeffs,x):
    y=0*x
    for c in reversed(coeffs):
        y=y*x+c
    return y


def trim(p):
    while p and not p[-1]:
        p.pop()
    return p


class RootPair:
    zero_value=ZERO
    unit=ONE
    def __init__(self,f,i,g,j):
        self.indices=tuple(f),i,tuple(g),j
        self.a,self.b=roots(tuple(f))[i],roots(tuple(g))[j]
        self.F,self.G=fmpq_poly(list(f)), fmpq_poly(list(g))
        self.fa=Q.from_dict({(k,0):c for k,c in enumerate(f)})
        self.gb=Q.from_dict({(0,k):c for k,c in enumerate(g)})

    def reduce(self,h):
        return (h%self.fa)%self.gb

    def from_chart(self,h):
        return self.reduce(Q.from_dict(h.to_dict()))

    def divrem(self,h,k):
        r=list(h)
        q=[fmpq_poly() for _ in range(max(0,len(h)-len(k)+1))]
        d,iv,_=k[-1].xgcd(self.F)
        assert d==1
        while len(r)>=len(k):
            t=len(r)-len(k)
            e=q[t]=(r[-1]*iv)%self.F
            for n,c in enumerate(k):
                r[t+n]-=(c*e)%self.F
            trim(r)
        return trim(q),r

    def at_box(self,h):
        f,i,g,j=self.indices
        a,b=roots(f)[i],roots(g)[j]
        return evaluate([evaluate(p.coeffs(),a) for p in h],b)

    def coeffs(self,h):
        d={}
        for (i,j),v in h.terms():
            d.setdefault(int(j),{})[int(i)]=v
        return [fmpq_poly([d.get(j,{}).get(i,0) for i in range(1+max(d.get(j,{0:0})))])
                for j in range(max(d,default=-1)+1)]

    def approx(self,h):
        return self.at_box(self.coeffs(h))

    def zero(self,h):
        if not h:
            return True
        co=self.coeffs(h)
        if not self.at_box(co).contains(0):
            return False
        # G is square-free and a is a root of the irreducible F.
        G=[fmpq_poly([c]) for c in self.G.coeffs()]
        x,y=G,co
        while y:
            x,y=y,self.divrem(x,y)[1]
        if len(x)==1:
            return False
        if len(x)==len(G):
            return True
        other,r=self.divrem(G,x)
        assert not r
        for bits in (ctx.prec,256,512,1024,2048,4096):
            with ctx.workprec(bits):
                if not self.at_box(x).contains(0):
                    return False
                if not self.at_box(other).contains(0):
                    return True
        raise ArithmeticError("Root boxes do not separate two coprime factors.")


class ExactShape(chart.CurvePlane):
    def __init__(self,f,i,g,j,sign):
        self.field=single_field(f,i,g,j) or RootPair(f,i,g,j)
        self.r=self.field.from_chart(chart.rad)
        self.sign=sign
        self.zero=(self.field.zero_value,self.field.zero_value)
        self.one=(self.field.unit,self.field.zero_value)
        self.core=[tuple(self.value(v) for v in p)+(self.one,) for p in chart.points]
        self.L=[self.value(v) for v in chart.squares]

    def value(self,v):
        return tuple(self.field.from_chart(h) for h in v)

    def mul(self,u,v):
        a,b=u
        c,d=v
        red=self.field.reduce
        return red(a*c+self.r*red(b*d)),red(a*d+b*c)

    def vanishes(self,v):
        a,b=v
        if self.field.zero(b):
            return self.field.zero(a)
        if not self.field.zero(self.field.reduce(a*a-self.r*self.field.reduce(b*b))):
            return False
        # Nonzero b and positive R imply nonzero a here.
        for bits in (ctx.prec,256,512,1024,2048,4096):
            with ctx.workprec(bits):
                ab=self.field.approx(a)*self.field.approx(b)
                if ab>0 or ab<0:
                    return ab*self.sign<0
        raise ArithmeticError("The signs of nonzero radical coefficients were unresolved.")

    def incidence(self,pts):
        if len(pts)==3:
            a,b,c=pts
            return self.cross(self.vector(b,a),self.vector(c,a))
        a,b,c,d=pts
        u,v,w=[self.vector(x,d) for x in (a,b,c)]
        total=self.zero
        for x,y,z,j,k in ((u,v,w,b,c),(v,w,u,c,a),(w,u,v,a,b)):
            value=self.mul(self.norm(x),self.cross(y,z))
            total=add(total,self.mul(self.mul(j[2],k[2]),value))
        return total

    def spoke(self,q,p,r):
        return sub(self.norm(self.vector(q,p)), self.mul(self.mul(q[2],q[2]),self.L[r]))

    def metric_incidence(self,pts):
        def d(p,q):
            return self.norm(self.vector(p,q))
        if len(pts)==3:
            p,q,r=pts
            x=self.mul(d(p,q),self.mul(r[2],r[2]))
            y=self.mul(d(p,r),self.mul(q[2],q[2]))
            z=self.mul(d(q,r),self.mul(p[2],p[2]))
        else:
            p,q,r,s=pts
            x=self.mul(d(p,q),d(r,s))
            y=self.mul(d(p,r),d(q,s))
            z=self.mul(d(p,s),d(q,r))
        w=sub(x,add(y,z))
        return sub(self.mul(w,w),tuple(4*a for a in self.mul(y,z)))
