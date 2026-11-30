"""Count all unlabelled six-edge graphs on ten vertices and audit the graph deduction."""
from collections import Counter
from itertools import combinations, permutations, product


def canonical(n,edges):
    edges=set(tuple(sorted(e)) for e in edges)
    degrees=[sum(i in e for e in edges) for i in range(n)]
    groups=[[i for i,x in enumerate(degrees) if x==d] for d in sorted(set(degrees))]
    def represent(order):
        return tuple((i,j) for i,j in combinations(range(n),2) if tuple(sorted((order[i],order[j]))) in edges)
    return min(represent(sum(p,())) for p in product(*(permutations(g) for g in groups)))


def components():
    current={(2,((0,1),))}
    result=[]
    for size in range(1,7):
        result.extend(sorted(current))
        if size==6: break
        nxt=set()
        for n,edges in current:
            for v in range(n):
                nxt.add((n+1,canonical(n+1,edges+((v,n),))))
            for e in combinations(range(n),2):
                if e not in edges: nxt.add((n,canonical(n,edges+(e,))))
        current=nxt
    return result


def run():
    types=components()
    totals=Counter()
    outcomes=[]
    def visit(first, vertices, edges):
        if len(edges)==6:
            totals['all']+=1
            degrees=[sum(i in e for e in edges) for i in range(10)]
            if max(degrees)>2: return
            totals['degree']+=1
            junction=[i for i,x in enumerate(degrees) if x==2]
            if any(tuple(sorted(e)) not in edges for e in combinations(junction,2)): return
            totals['both']+=1
            alpha=max(k for k in range(11) if any(all(a not in s or b not in s for a,b in edges)
                                                      for s in combinations(range(10),k)))
            assert alpha==5
            for v in junction:
                rem=[(a,b) for a,b in edges if v not in (a,b)]
                assert len(rem)==4 and len(set(sum((list(e) for e in rem),[])))==8
            outcomes.append((len(junction),degrees.count(0)))
            return
        for i in range(first,len(types)):
            n,component=types[i]
            if n+vertices>10 or len(edges)+len(component)>6:continue
            visit(i,vertices+n,edges+tuple((a+vertices,b+vertices) for a,b in component))
    visit(0,0,())
    print('Six-edge graph counts:',dict(totals),'; (degree two,isolated):',sorted(outcomes),flush=True)
    assert sorted(outcomes)==[(2,0),(3,1)]
    colorings=set(permutations((1,2,2,3,3,3)))
    color_counts=[]
    for orders in [((0,1,2),(2,1,0)),tuple(permutations(range(3)))]:
        canonical_colors={min(tuple(w[i] for i in order)+tuple(sorted(w[3:])) for order in orders)
                          for w in colorings}
        color_counts.append(len(canonical_colors))
    assert color_counts==[12,6]
    print('Assignments of the three rare lengths up to symmetry: 12 on the path pattern and 6 on the triangle pattern.',flush=True)
    # A real planar configuration with the requested multiplicities but bad incidences.
    from controls import NEAR,inspect
    distances={}
    for i,j in combinations(range(10),2):
        x,y=NEAR[i][0]-NEAR[j][0],NEAR[i][1]-NEAR[j][1]
        distances[i,j]=x*x+x*y+y*y
    counts=Counter(distances.values())
    assert sorted(counts.values())==list(range(1,10))
    rare=[edge for edge,z in distances.items() if counts[z]<=3]
    assert max(sum(v in edge for edge in rare) for v in range(10))==3
    covers=[max(sum(t for _,t in Counter(distances[e] for e in combinations(v,2)).most_common(6))
                for v in combinations(range(10),n)) for n in (7,8,9)]
    assert covers==[21,27,33] and [len(a) for a in inspect(NEAR,(1,1,1))[1:]]==[2,2]
    print('Raw ten-point near miss: one rare degree three, 27 of 28 and 33 of 36 pairs covered, two collinear triples and two concyclic quadruples.',flush=True)
    return totals

if __name__=='__main__': run()
