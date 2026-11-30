"""Join residual six-point words on a common ordered five-point subset."""
from collections import defaultdict
from itertools import permutations
from inputs import HERE, matrix, table
from overlap import encoded, orbit, word


def join(cap):
    six = [matrix(w,6,lex=True) for w in table("E1_U.txt.gz")]
    ordered = set().union(*(orbit(d) for d in six))
    by_five = defaultdict(set)
    for w in ordered:
        by_five[w[:10]].add(w[10:])
    drops = [tuple(i for i in range(7) if i!=j) for j in range(5)]
    seen,answer = set(),set()
    for d in six:
        start = word(d,range(6))
        used = max(start[:10])+1
        for tail in by_five[start[:10]]:
            count = max(0,max(tail)+1-used)
            for assigned in permutations(range(used,cap),count):
                names = tuple(range(used))+assigned
                base = start+bytes(names[i] for i in tail)
                for last in range(cap):
                    full = base+bytes([last])
                    if len(set(full))!=cap:
                        continue
                    seven = matrix(full,7)
                    w = word(seven,range(7))
                    if w in seen or any(word(seven,s) not in ordered for s in drops):
                        continue
                    eq = orbit(seven)
                    seen.update(eq)
                    answer.add(encoded(min(eq)))
    return sorted(answer)


if __name__=="__main__":
    result = join(7)
    print("Seven labels, all six-point deletions residual:",len(result),result)
