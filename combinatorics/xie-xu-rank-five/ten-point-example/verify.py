"""Verify the proposed example directly on labelled sets. Python 3.10+."""
from itertools import combinations
from math import prod


def require(condition, message):
    if not condition:
        raise ValueError(message)


def labelled_family(t):
    a, b = 2*t, 2*t+1
    pairs = [frozenset((2*i,2*i+1)) for i in range(t)]
    ground = frozenset(range(2*t+2))
    family = set()
    for k in range(len(ground)+1):
        for seq in combinations(ground,k):
            s = frozenset(seq)
            doubles = sum(pair <= s for pair in pairs)
            if not ({a,b} <= s) and doubles <= (0 if a in s else 1):
                family.add(s)
    return ground,family


def inspect(ground,family):
    require(frozenset() in family, "missing empty set")
    require(all(s <= ground and all(s-{v} in family for v in s) for s in family),
            "downward closure failed")
    n = len(ground)
    counts, anti = [0]*(n+1),[0]*(n+1)
    comparisons = 0
    failures = []
    for s in family:
        counts[len(s)] += 1
        anti[len(s)] += ground-s in family
        for t in family:
            if len(t)<len(s)+2:
                continue
            comparisons += 1
            if not any(s|{x} in family for x in t-s):
                failures.append((s,t))
    return counts,anti,comparisons,failures


def margins(counts):
    n = len(counts)-1
    for k in range(1,n):
        square = counts[k]**2
        cross = counts[k-1]*counts[k+1]
        yield (square-cross, k*square-(k+1)*cross,
               k*(n-k)*square-(k+1)*(n-k+1)*cross)


def weighted_counts(ground, family, weights):
    counts = [0]*(len(ground)+1)
    for s in family:
        counts[len(s)] += prod(weights[x] for x in s)
    return counts


def main():
    for t in (3,4,5):
        ground,family = labelled_family(t)
        counts,anti,comparisons,bad = inspect(ground,family)
        k=t+1
        require(not bad and anti[k-1] == t*2**(t-1) and anti[k]==2**(t+1),
                "literal axiom or coloring count disagrees")
        margin = k*anti[k]-(k+1)*anti[k-1]
        coefficient_margins = list(margins(counts))
        require(all(min(row)>=0 for row in coefficient_margins),
                "unweighted coefficient inequality failed")
        if t==4:
            require(len(family)==459 and comparisons==37928 and margin==-32 and
                    counts==[1,10,44,108,152,112,32,0,0,0,0] and anti[4:7]==[32]*3,
                    "ten-point certificate disagreement")
            for weights in ([2,3,5,7,11,13,17,19,23,29], list(range(10))):
                require(all(min(row)>=0 for row in margins(weighted_counts(ground,family,weights))),
                        "weighted coefficient control failed")
        print("pairs", t,"rank counts",counts,"antipodal counts",anti,
              "eligible ordered pairs",comparisons,"augmentation failures",len(bad),
              "middle margin",margin)
        print("unweighted Xie-Xu margins at positive inner levels",
              coefficient_margins[:k])
    ground = frozenset(range(10))
    full = {frozenset(s) for k in range(7) for s in combinations(ground,k)}
    _,anti,_,bad = inspect(ground,full)
    require(not bad and 5*anti[5]==6*anti[4]==1260, "uniform control")
    print("uniform rank-six control", anti[4:6], "two sides", 1260,1260)


if __name__=="__main__":
    main()
