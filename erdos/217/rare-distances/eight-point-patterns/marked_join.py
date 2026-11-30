"""Independent two-deletion join for nine-point and eight-point distance patterns."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import argparse
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "matching-join"))
from join import MATCH, edges, images, rename, residuals, restrict, subsets, unrestricted


@lru_cache(None)
def partitions(j):
    out = [()]
    for _ in range(j):
        out = [prev+(c,) for prev in out for c in range(max(prev,default=-1)+2)]
    return tuple(out)


def label_pairs(w, pattern):
    result = bytearray(w)
    for i,c in enumerate(pattern):
        a,b = 2*i,2*i+1
        result[b*(b-1)//2+a] = MATCH+c
    return bytes(result)


def accepted(w, n, six):
    if any(len(set(f(w))) < 7 for f in subsets(n,7)):
        return False
    for f in subsets(n,6):
        sub = f(w)
        if len(set(sub)) <= 6 and unrestricted(sub) not in six:
            return False
    return True


def common_tests(w, n):
    # A point has at most three neighbors at one distance. Each marked edge
    # has distinct endpoints, so only ordinary colors can violate this bound.
    for vertex in range(n):
        hist = Counter(c for c,e in zip(w,edges(n)) if c < MATCH and vertex in e)
        if hist and max(hist.values()) >= 4:
            return False
    freq = sorted(Counter(c for c in w if c < MATCH).values(), reverse=True)
    return all(c <= 9-i for i,c in enumerate(freq))


def lex_word(w,n):
    return "".join(str(1+w[b*(b-1)//2+a]) for a,b in combinations(range(n),2))


def join_stage(base, num_pairs, six):
    n = 6+num_pairs
    old = n-1
    width = (n-2)*(n-3)//2
    right = defaultdict(set)
    for word in base:
        for view in images(word,num_pairs-1):
            right[view[:width]].add(view[width:])

    first_vertex = 2*(num_pairs-1)
    new_order = restrict((*range(first_vertex),n-2,n-1,*range(first_vertex,n-2)))
    tried, known = set(), set()
    result = []
    labeled = set()
    for word in base:
        for last in range(first_vertex,old):
            perm = (*range(last),*range(last+1,old),last)
            left = rename(restrict(perm)(word))
            common = left[:width]
            used = len(set(common)-{MATCH})
            for more in right[common]:
                fresh = len(set(more)-set(common)-{MATCH})
                for assign in permutations(range(used,6),fresh):
                    mapping = dict(enumerate(assign,used))
                    mapped = bytes(mapping.get(c,c) for c in more)
                    z = rename(new_order(left+mapped+bytes([MATCH])))
                    if z in known or z in tried:
                        continue
                    tried.add(z)
                    if not common_tests(z,n):
                        continue
                    vals = [label_pairs(z,part) for part in partitions(num_pairs)]
                    valid = [v for v in vals if accepted(v,n,six)]
                    if not valid:
                        continue
                    # Iterate every partition before reducing the matching symmetries.
                    # Thus no assigned choice for the unequal marked edge is lost.
                    known.update(images(z,num_pairs))
                    labeled.update(lex_word(v,n) for v in valid)
                    result.append(min(images(z,num_pairs)))
    print("Deletion join:", n, "points,",len(tried),"candidates,",
          len(result),"unlabeled marked patterns,",len(labeled),"partitioned representatives",flush=True)
    return result, sorted(labeled)


def run(path):
    base = residuals()
    six = set().union(*(images(w,0) for w in base))
    assert len(six)==87260
    with path.open("w",encoding="ascii") as out:
        for j in range(1,4):
            base, words = join_stage(base,j,six)
            for w in words:
                print(6+j,w,file=out)
            out.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
