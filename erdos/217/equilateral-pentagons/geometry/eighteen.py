"""Verify one 18-match real configuration using only Python's standard library."""

from itertools import combinations
from math import isqrt, sqrt


# Each triple represents a + b*u + c*u², where u³ + 3u² + 39u - 27 = 0.
# Coordinates (x,y) represent the Euclidean point (x,sqrt(3)*y).
POINTS = [
    ((45,12,3),(27,0,1)), ((0,0,0),(0,0,0)), ((72,0,0),(0,0,0)),
    ((27,0,1),(27,8,1)), ((9,12,3),(-9,0,1)),
    ((63,6,3),(-9,-6,-1)), ((27,6,3),(27,-6,-1)), ((54,6,0),(18,-6,0)),
    ((36,-18,-2),(0,2,-2)), ((27,6,3),(-27,6,1)),
]
CORE_PAIRS = [(0,1),(0,2),(0,3),(1,3),(1,4),(2,4)]
EXPECTED = [(0,0,4,-1,1),(4,1,5,-1,5),(4,3,2,-1,5),(5,4,-1,5,-1),(-1,1,5,-1,2)]


def product(a,b):
    p = [0]*5
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            p[i+j] += x*y
    for k in (4,3):
        p[k-3] += 27*p[k]
        p[k-2] -= 39*p[k]
        p[k-1] -= 3*p[k]
    return tuple(p[:3])


def check(pts, add, sub, mul, zero):
    def distance(a,b):
        x,y = sub(a[0],b[0]),sub(a[1],b[1])
        v = mul(y,y)
        return add(mul(x,x), add(v,add(v,v)))
    def area(a,b,c):
        return sub(mul(sub(b[0],a[0]),sub(c[1],a[1])),mul(sub(b[1],a[1]),sub(c[0],a[0])))

    for a,b,c in combinations(pts,3):
        assert area(a,b,c) != zero
    for a,b,c,d in combinations(pts,4):
        terms = [mul(distance(v,d),area(d,w,x)) for v,w,x in ((a,b,c),(b,c,a),(c,a,b))]
        assert add(terms[0],add(terms[1],terms[2])) != zero
    lengths = [distance(pts[i],pts[j]) for i,j in CORE_PAIRS]
    assert zero not in lengths and len(set(lengths)) == 6
    assert all(distance(pts[i],pts[(i+1)%5]) == lengths[0] for i in range(5))
    # 2 (BC dot EA) = side squared in the metric diag(1,3).
    x = mul(sub(pts[2][0],pts[1][0]),sub(pts[0][0],pts[4][0]))
    y = mul(sub(pts[2][1],pts[1][1]),sub(pts[0][1],pts[4][1]))
    dot = add(x,add(y,add(y,y)))
    assert add(dot,dot) == lengths[0]
    rows = []
    for q in pts[5:]:
        ds = [distance(q,p) for p in pts[:5]]
        rows.append(tuple(lengths.index(d) if d in lengths else -1 for d in ds))
    assert rows == EXPECTED and sum(i >= 0 for row in rows for i in row) == 18
    return len({distance(a,b) for a,b in combinations(pts,2)})


def cubic(t):
    return t**3+3*t*t+39*t-27


def evaluate(a,t):
    return a[0]+t*(a[1]+t*a[2])


def verify():
    def add(a,b):
        return tuple(x+y for x,y in zip(a,b))
    def sub(a,b):
        return tuple(x-y for x,y in zip(a,b))
    count = check(POINTS,add,sub,product,(0,0,0))
    print('Repeated lengths by row: 4 4 4 3 3. Total 18 of 25.')
    print('Distinct distances on the ten points:',count)
    # This second calculation uses ordinary integers and a root modulo a prime.
    for p in range(5,1000):
        if any(p%d == 0 for d in range(2,isqrt(p)+1)):
            continue
        for t in range(p):
            if cubic(t)%p:
                continue
            pts = [tuple(evaluate(q,t)%p for q in point) for point in POINTS]
            try:
                distinct = check(pts,lambda a,b:(a+b)%p,lambda a,b:(a-b)%p,lambda a,b:a*b%p,0)
            except AssertionError:
                continue
            if distinct == count:
                print(f'All 120 triangle and 210 circle determinants pass modulo {p} at u={t}.')
                return
    raise AssertionError('No finite-field control reproduced the exact table.')


def draw(path):
    from matplotlib import pyplot as plt
    from matplotlib.patches import Rectangle
    lo,hi = 0.,1.
    for _ in range(55):
        m = (lo+hi)/2
        if cubic(m) > 0:
            hi = m
        else:
            lo = m
    t = (lo+hi)/2
    pts = [(evaluate(x,t)/72,sqrt(3)*evaluate(y,t)/72) for x,y in POINTS]
    fig,(geo,tab) = plt.subplots(1,2,figsize=(8.9,4.25),gridspec_kw={'width_ratios':[1.12,1]})
    fig.subplots_adjust(left=.045,right=.97,bottom=.16,top=.82,wspace=.13)
    ink,blue,orange,soft = '#172f3d','#236b68','#ad512c','#dae9e5'
    fig.suptitle('18 of 25 segments repeat a pentagon length',fontsize=17,color=ink,weight='bold',y=.965)
    for ax,title in ((geo,'The ten points'),(tab,'The 25 comparisons')):
        ax.set_title(title,loc='left',color=ink,fontsize=11,pad=9)
        ax.axis('off')
    geo.plot(*zip(*(pts[:5]+pts[:1])),color=blue,lw=1.7,zorder=1)
    for i,k in enumerate(EXPECTED[0]):
        if k >= 0:
            geo.plot(*zip(pts[5],pts[i]),color=orange,ls='--',lw=.85,alpha=.8,zorder=0)
    labels = 'ABCDE12345'
    for i,(x,y) in enumerate(pts):
        if i == 8:
            # The true point is just above BC. A large disk would conceal that gap.
            geo.scatter(x,y,s=7,color=orange,linewidth=0,zorder=5)
            geo.annotate('4',(x,y),xytext=(-13,13),textcoords='offset points',
                         color=orange,fontsize=9,weight='bold',
                         arrowprops={'arrowstyle':'-','color':orange,'lw':.7,'shrinkB':2})
            continue
        geo.scatter(x,y,s=145,color=blue if i < 5 else orange,edgecolor='white',linewidth=.8,zorder=3)
        geo.text(x,y,labels[i],ha='center',va='center',color='white',fontsize=8.4,weight='bold',zorder=4)
    geo.set_aspect('equal')
    geo.margins(.12)
    names = ['side','AC','AD','BD','BE','CE']
    for x,label in enumerate('ABCDE'):
        tab.text(x,.82,label,ha='center',va='center',weight='bold',color=blue)
    for y,row in enumerate(EXPECTED):
        tab.text(-.77,-y,str(y+1),ha='center',va='center',weight='bold',color=orange)
        for x,k in enumerate(row):
            tab.add_patch(Rectangle((x-.47,-y-.43),.94,.86,linewidth=0,
                                    facecolor=soft if k >= 0 else '#f1f2f1'))
            tab.text(x,-y,names[k] if k>=0 else '–',ha='center',va='center',
                     color=ink if k>=0 else '#929996',fontsize=9)
    tab.set(xlim=(-1.2,4.65),ylim=(-4.65,1.2))
    fig.text(.047,.061,'Each filled cell names a length among A–E. Dashed segments show the first row.',
             color=ink,fontsize=10)
    fig.savefig(path,dpi=190,bbox_inches='tight',facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--figure',metavar='PATH')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    verify()
    if args.figure:
        draw(args.figure)
