"""Circle and bisector templates over a number field or its prime-field image."""
from itertools import combinations, product
from functools import lru_cache


EDGES = list(combinations(range(6), 2))
TRIPLES = list(combinations(range(6), 3))


class Frame:
    def __init__(self, points, metric, lengths, reduce, divide):
        self.P, self.H, self.z = points, metric, lengths
        self.red, self.div = reduce, divide
        a,b,c = metric
        self.grad = [(reduce(a*x+b*y), reduce(b*x+c*y)) for x,y in points]
        self.norms = [self.dot(x,x) for x in points]
        self.D = [[reduce(self.norms[i]+self.norms[j]-2*self.dot(p,q))
                   for j,q in enumerate(points)] for i,p in enumerate(points)]
        self.zero = self.norms[0]-self.norms[0]
        self.one = self.zero+1
        self.det = reduce(a*c-b*b)
        self.forms = []
        self.chords = []
        for i,j in EDGES:
            dx,dy = points[j][0]-points[i][0],points[j][1]-points[i][1]
            sx,sy = self.grad[j][0]-self.grad[i][0],self.grad[j][1]-self.grad[i][1]
            self.forms.append((reduce(2*sx),reduce(2*sy),self.zero,reduce(self.norms[i]-self.norms[j])))
            self.chords.append(((reduce(dx),reduce(dy)),(reduce(-sy),reduce(sx)),
                                divide(self.one,2*self.D[i][j]), divide(self.one,self.det*self.D[i][j])))
        for i,(sx,sy) in enumerate(self.grad):
            for r in lengths:
                self.forms.append((reduce(-2*sx),reduce(-2*sy),self.one,reduce(self.norms[i]-r)))
        self.forbidden = []
        for i,j in EDGES:
            x,y = points[i]
            u,v = points[j]
            self.forbidden.append((reduce(y-v),reduce(u-x),self.zero,reduce(x*v-y*u)))
        # The circle through three core points has equation Q(x,y)+Ax+By+C=0.
        for i,j,k in TRIPLES:
            x,y = points[i]
            u,v = points[j][0]-x,points[j][1]-y
            s,t = points[k][0]-x,points[k][1]-y
            h,l = self.norms[i]-self.norms[j],self.norms[i]-self.norms[k]
            determinant = reduce(u*t-v*s)
            A,B = reduce(h*t-l*v),reduce(u*l-s*h)
            self.forbidden.append((A,B,determinant,reduce(-A*x-B*y-determinant*self.norms[i])))

    def dot(self,p,q):
        a,b,c = self.H
        return self.red(p[0]*(a*q[0]+b*q[1])+p[1]*(b*q[0]+c*q[1]))

    def circle(self, i, r):
        return 15+i*len(self.z)+r

    def ids(self):
        yield from combinations(range(15),2)
        for i,j in EDGES:
            for r,s in product(range(len(self.z)),repeat=2):
                yield self.circle(i,r),self.circle(j,s)
        if len(self.z)==5:
            for edge,(i,j) in enumerate(EDGES):
                for k in range(6):
                    if k!=i and k!=j:
                        for r in range(5):
                            yield edge,self.circle(k,r)

    def make(self, ids):
        """Write each point as m+t*w with t^2=h. None means parallel bisectors."""
        first, second = ids
        mod = self.red
        if second<15:
            a,b,_,c = self.forms[first]
            d,e,_,f = self.forms[second]
            determinant = mod(a*e-b*d)
            if not determinant:
                return None
            return ((self.div(b*f-e*c,determinant),self.div(c*d-f*a,determinant)),
                    (self.zero,self.zero),self.zero)
        k,r = divmod(second-15,len(self.z))
        if first<15:
            edge = first
            i,j = EDGES[edge]
            offset = self.D[k][j]-self.D[k][i]
        else:
            i,s = divmod(first-15,len(self.z))
            edge = EDGES.index((i,k))
            # Center the circle at k. Form its line with the circle at i.
            offset = -self.D[i][k]+self.z[s]-self.z[r]
        v,w,half_inverse,inverse_w2 = self.chords[edge]
        alpha = mod(offset*half_inverse)
        x,y = self.P[k]
        m = mod(x+alpha*v[0]),mod(y+alpha*v[1])
        h = mod((self.z[r]-alpha*alpha*self.D[EDGES[edge][0]][EDGES[edge][1]])*inverse_w2)
        return m,w,h

    def lift(self, model):
        m,w,h = model
        return ((*m,self.red(self.dot(m,m)+h*self.dot(w,w)),self.one),
                (*w,self.red(2*self.dot(m,w)),self.zero))
