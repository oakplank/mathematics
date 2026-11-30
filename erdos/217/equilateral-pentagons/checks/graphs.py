"""Check every independent five-set of each possible ten-vertex rare graph."""
from collections import Counter
from itertools import combinations


def run():
    pairs=((4,5),(6,7),(8,9))
    answer=[]
    for name,edges in (("path",((0,1),(1,2),(2,3),*pairs)),
                       ("triangle",((0,1),(1,2),(0,2),*pairs))):
        counts=Counter()
        for core in combinations(range(10),5):
            if any(a in core and b in core for a,b in edges):
                continue
            missed=[tuple(p for p in core if tuple(sorted((p,q))) in edges)
                    for q in range(10) if q not in core]
            roles={s[0] for s in missed if len(s)==1}
            counts[tuple(sorted(5-len(s) for s in missed)),len(roles)]+=1
        assert sum(counts.values())==24
        assert min(k[1] for k in counts)==4
        print(name,dict(counts))
        answer.append(counts)
    return answer


if __name__=="__main__":
    run()
