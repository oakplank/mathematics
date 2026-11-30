"""Rebuild the example from graph cycles and from facets. Python 3.10+."""
import argparse
import subprocess
import sys
from collections import Counter
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory


def require(test, message):
    if not test:
        raise ValueError(message)


def submasks(mask):
    current = mask
    while current:
        yield current
        current = (current-1) & mask
    yield 0


def forest(edge_set, edges, vertices):
    parent = list(range(vertices))

    def root(v):
        while parent[v]!=v:
            v = parent[v]
        return v

    for i, (u,v) in enumerate(edges):
        if edge_set >> i & 1:
            u,v = root(u),root(v)
            if u==v:
                return False
            parent[v]=u
    return True


def independent_review():
    n=10
    full=(1<<n)-1
    # Vertices 0 and 1 are the hubs. Vertex 6 is the pendant vertex.
    edges = [edge for i in range(2,6) for edge in [(0,i),(i,1)]] + [(0,1),(0,6)]
    cycle_matroid = {s for s in range(full+1) if forest(s, edges, 7)}
    family = {s for s in cycle_matroid if s & 768 != 768}
    facets = set()
    for choices in product((0,1), repeat=4):
        transversal = sum(1<<(2*i+bit) for i,bit in enumerate(choices))
        facets.add(transversal | (1<<8))
        for i,bit in enumerate(choices):
            facets.add(transversal | (1<<(2*i+1-bit)) | (1<<9))
    face_family = set().union(*(set(submasks(f)) for f in facets))
    require(face_family==family and len(family)==459 and len(facets)==48, "facet vs graph")
    rank_gaps = Counter()
    for restriction in range(full+1):
        candidates = {f & restriction for f in facets}
        sizes = [s.bit_count() for s in candidates
                 if not any(s!=t and s&t==s for t in candidates)]
        rank_gaps[max(sizes)-min(sizes)] += 1
    require(set(rank_gaps)=={0,1} and sum(rank_gaps.values())==1024, "restricted ranks")
    balanced = {min(s,full^s) for s in family if s.bit_count()==5 and full^s in family}
    small = {s for s in family if s.bit_count()==4 and full^s in family}
    require(len(balanced)==16 and len(small)==32, "unordered partitions")
    compatible = 0
    degree = Counter()
    for s in small:
        extensions = sum(1<<x for x in range(n) if not (s>>x)&1
                         and min(s|(1<<x),full^(s|(1<<x))) in balanced)
        degree[extensions.bit_count()] += 1
        for t in small:
            require(extensions & (full^t), "selected four-set pair fails augmentation")
            if s&t==0:
                require((full^(s|t)) & extensions == full^(s|t), "missing forced disjoint split")
            compatible += 1
    require(degree=={2:32} and compatible==1024, "extension degrees")
    print("Graph vs 48 facets: 459 equal feasible sets; gaps in all 1024 restrictions",
          sorted(rank_gaps.items()))
    print("Unordered balanced partitions",len(balanced),"small sides",len(small),
          "balanced extensions per small side",sorted(degree.items()),
          "ordered compatibility checks",compatible)
    good = Counter()
    failures = []
    for free in range(1,full+1):
        size=free.bit_count()
        if size%2:
            continue
        k=size//2
        for fixed in submasks(full^free):
            if fixed not in family:
                continue
            anti=Counter(side.bit_count() for side in submasks(free)
                        if (side|fixed) in family and ((free^side)|fixed) in family)
            margin=k*anti[k]-(k+1)*anti[k-1]
            if margin<0:
                failures.append((free,fixed,margin))
            else:
                good[size]+=1
    require(failures==[(full,0,-32)], "conditioning outcome")
    print("Proper positive-probability even conditionings passed",sorted(good.items()),
          "total",sum(good.values()),"full failure",failures[0][2])


def check_earlier_lemmas():
    folder = Path(__file__).resolve().parent
    old = folder.parent / "astra-two-matroids"
    for script in ("replay.py","spot_check.py","review.py"):
        subprocess.run([sys.executable,"-I","-B","-O",old/script],check=True)
    with TemporaryDirectory(dir=folder, prefix="eight-point-") as build:
        for name in ("check_eight","verify_intervals"):
            executable = Path(build)/name
            subprocess.run(["g++","-std=c++14","-O3","-Wall","-Wextra","-pedantic",
                            old/(name+".cpp"),"-o",executable],check=True)
            run = subprocess.run([executable],check=True,capture_output=True,text=True)
            recorded = (old/(name+".out")).read_text(encoding="ascii")
            require(recorded.splitlines()==run.stdout.splitlines(), name+" regression")
            print(name,"complete output matched the recorded file",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lemmas",action="store_true",help="also rebuild both eight-point proofs with GCC")
    options=parser.parse_args()
    independent_review()
    if options.lemmas:
        check_earlier_lemmas()
