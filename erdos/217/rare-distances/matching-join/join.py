"""Independent deletion join for six ordinary labels and j equal disjoint edges.

At size 6+j, slots 0,1 and 2,3 etc. hold the distinguished pairs.
Every join glues two complete lists at the preceding size on 4+j vertices.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations, product
from operator import itemgetter
from pathlib import Path
from gzip import decompress

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "five-distance-cores" / ".scratch" / "E1_U.txt.gz"
DIGEST = "cbd6781f94f2e2f9de47202ee7b60965e7c5f69e977789accee356f376e4214a"
MATCH = 6


def edges(n):
    return [(i,j) for j in range(n) for i in range(j)]


def rename(w):
    labels = {}
    return bytes(MATCH if c == MATCH else labels.setdefault(c, len(labels)) for c in w)


def unrestricted(w):
    labels = {}
    return bytes(labels.setdefault(c,len(labels)) for c in w)


@lru_cache(None)
def restrict(order):
    def pos(a,b):
        i,j = sorted((a,b))
        return j*(j-1)//2+i
    return itemgetter(*(pos(order[i],order[j]) for i,j in edges(len(order))))


def residuals():
    data = SOURCE.read_bytes()
    assert sha256(data).hexdigest() == DIGEST
    source = []
    for line in decompress(data).decode('ascii').splitlines():
        w = line.split()[0]
        e = dict(zip(combinations(range(6),2), (int(c)-1 for c in w), strict=True))
        source.append(rename(e[a,b] for a,b in edges(6)))
    assert len(source) == 187
    return source


@lru_cache(None)
def symmetries(j):
    n = 6+j
    orders = []
    for pp in permutations(range(j)):
        for flips in product(range(2), repeat=j):
            head = tuple(2*p + (i^b) for p,b in zip(pp,flips) for i in (0,1))
            orders.extend(head+f for f in permutations(range(2*j,n)))
    return [restrict(order) for order in orders]


def images(w,j):
    return {rename(f(w)) for f in symmetries(j)}


@lru_cache(None)
def subsets(n,k):
    return [restrict(v) for v in combinations(range(n),k)]


def valid(w, n, six):
    # Direct tests on all subsets, without relying on a chosen growth order.
    for f in subsets(n,7):
        if len(set(f(w))) != 7:
            return False
    for f in subsets(n,6):
        part = f(w)
        if len(set(part)) < 7 and unrestricted(part) not in six:
            return False
    for v in range(n):
        if max(Counter(w[i] for i,e in enumerate(edges(n)) if v in e).values()) > 3:
            return False
    counts = sorted(Counter(c for c in w if c != MATCH).values(), reverse=True)
    return all(k <= 9-i for i,k in enumerate(counts))


def next_stage(base,j,six):
    n = 6+j
    old = n-1
    width = (n-2)*(n-3)//2
    allowed = defaultdict(set)
    for w in base:
        for v in images(w,j-1):
            allowed[v[:width]].add(v[width:])

    seen = set()
    accepted = []
    tried = set()
    # The new pair is at the end of a generated word. Move it next to the
    # other distinguished pairs for the next stage.
    start = 2*(j-1)
    arrange = restrict((*range(start),old-1,old,*range(start,old-1)))
    for w in base:
        for last in range(start,old):
            order = (*range(last),*range(last+1,old),last)
            first = rename(restrict(order)(w))
            prefix = first[:width]
            used = len(set(prefix)-{MATCH})
            for suffix in allowed[prefix]:
                extra = len(set(suffix)-set(prefix)-{MATCH})
                for labels in permutations(range(used,6),extra):
                    mapping = dict(enumerate(labels, used))
                    tail = bytes(mapping.get(x,x) for x in suffix)
                    z = rename(arrange(first+tail+bytes([MATCH])))
                    if z in tried or z in seen:
                        continue
                    tried.add(z)
                    if valid(z,n,six):
                        orbit = images(z,j)
                        seen.update(orbit)
                        accepted.append(min(orbit))
    print("Deletion join",n,"points, tested",len(tried),"representatives",len(accepted),flush=True)
    return sorted(accepted)


def run():
    base = residuals()
    six = set().union(*(images(w,0) for w in base))
    assert len(six) == 87260
    stages = [base]
    for j in (1,2,3):
        stages.append(next_stage(stages[-1],j,six))
    assert not stages[-1]
    return stages


if __name__ == "__main__":
    run()
