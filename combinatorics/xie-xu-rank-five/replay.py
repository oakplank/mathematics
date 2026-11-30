"""Direct subset checks, independent of any search reduction (Python 3.10+)."""

import argparse
import os
import subprocess
import sys
import tempfile
from collections import Counter
from itertools import combinations
from math import prod
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def subsets(vertices):
    return {frozenset(s) for k in range(len(vertices) + 1)
            for s in combinations(vertices, k)}


def inspect(vertices, family, gap=2):
    require(frozenset() in family, "missing empty set")
    require(all(s <= vertices for s in family), "element outside the ground set")
    require(all(s - {x} in family for s in family for x in s), "downset failure")
    counts = [0] * (len(vertices) + 1)
    antipodal = counts.copy()
    failures = []
    for s in family:
        counts[len(s)] += 1
        if vertices - s in family:
            antipodal[len(s)] += 1
        for t in family:
            if len(t) >= len(s) + gap and all(s | {x} not in family for x in t-s):
                failures.append((s, t))
    return counts, antipodal, failures


def margins(counts):
    n = len(counts) - 1
    def at(k):
        square = counts[k] ** 2
        prod = counts[k-1] * counts[k+1]
        return (square - prod, k*square - (k+1)*prod,
                k*(n-k)*square - (k+1)*(n-k+1)*prod)
    return [at(k) for k in range(1, n)]


def original_and_repairs():
    vertices = frozenset(range(1, 11))
    tri = frozenset((1, 2, 3))
    old = subsets(tri) | {frozenset((x,)) for x in vertices}
    counts, _, bad = inspect(vertices, old)
    require(set(bad) == {(frozenset((x,)), tri) for x in vertices - tri},
            "unexpected 2-augmentation failures")
    require(not inspect(vertices, old, 3)[2], "original fails 3-augmentation")
    require(counts[:4] == [1, 10, 3, 1] and margins(counts)[1] == (-1, -12, -126),
            "original coefficients")
    print("Example 4.5", counts, "2-augmentation failures", len(bad))
    for label, endpoint in [("one centre", lambda x: 1),
                            ("held-out three centres", lambda x: 1 + x % 3)]:
        repaired = old | {frozenset((x, endpoint(x))) for x in vertices-tri}
        counts, _, bad = inspect(vertices, repaired)
        require(not bad and counts[:4] == [1, 10, 10, 1], "minimum repair")
        require(all(all(v >= 0 for v in row) for row in margins(counts)),
                "repaired system violates the conjecture")
        print(label, counts, "index 2 margins", margins(counts)[1])


def frontier():
    vertices = frozenset(range(8))
    e = frozenset((0, 1, 2))
    a = frozenset((4, 5, 6, 7))
    edges = {e} | {frozenset((3, x, y)) for x, y in combinations(a, 2)}
    family = set().union(*(subsets(vertices-h) for h in edges))
    counts, anti, bad = inspect(vertices, family)
    require((anti[3], anti[4]) == (7, 8), "published frontier counts")
    print("Frontier", counts, "antipodal", anti,
          "failures by sizes", sorted(Counter((len(s), len(t)) for s,t in bad).items()))
    # A triple in F3 must augment toward the complement of every triple in F3.
    # For v45, the only currently balanced extensions are by 6 and 7.
    s = frozenset((3, 4, 5))
    t = vertices - frozenset((3, 6, 7))
    extensions = {x for x in vertices - s if s | {x} in family}
    require(extensions == {6, 7} and (s, t) in bad, "frontier exchange")
    for x in t - s:
        require(vertices - (s | {x}) in family, "complementary four-set missing")
    print("Any repair keeping the source sets must add a fifth balanced partition.")
    control = {s for s in subsets(vertices) if len(s) <= 5}
    _, anti, bad = inspect(vertices, control)
    require(not bad and 4*anti[4] == 5*anti[3] == 280, "full-layer equality control")
    _, full_anti, bad = inspect(vertices, subsets(vertices))
    require(not bad and full_anti[3:5] == anti[3:5], "untruncated equality control")

    held_out = {s for s in control if s.isdisjoint({0, 1}) or s.isdisjoint({2, 3})}
    counts, anti, bad = inspect(vertices, held_out)
    require(not bad and inspect(vertices, held_out, 1)[2], "held-out 2-matroid axiom")
    require(anti[3:5] == [8, 12], "held-out antipodal counts")
    require(all(min(row) >= 0 for row in margins(counts)), "held-out unweighted coefficients")
    for weights in [(2, 3, 5, 7, 11, 13, 17, 19), (1, 2, 5, 0, 3, 4, 1, 2)]:
        weighted = [0] * 9
        for s in held_out:
            weighted[len(s)] += prod(weights[v] for v in s)
        require(all(min(row) >= 0 for row in margins(weighted)), "held-out weighted coefficients")
    print("Held-out rank-five 2-matroid", counts, "F3,F4", anti[3:5])


def exhaustive_replay():
    folder = Path(__file__).resolve().parent
    subprocess.run([sys.executable, "-I", "-B", folder / "spot_check.py"], check=True)
    with tempfile.TemporaryDirectory(dir=folder, prefix="replay-build-") as temp:
        for name in ("check_eight", "verify_intervals"):
            executable = Path(temp) / (name + (".exe" if os.name == "nt" else ""))
            subprocess.run(["g++", "-std=c++14", "-O3", "-Wall", "-Wextra", "-pedantic",
                            str(folder / (name + ".cpp")), "-o", str(executable)], check=True)
            completed = subprocess.run([executable], check=True, stdout=subprocess.PIPE, text=True)
            recorded = (folder / (name + ".out")).read_text(encoding="ascii")
            require(completed.stdout.splitlines() == recorded.splitlines(), f"{name} output changed")
            print(name, completed.stdout.splitlines()[-1], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="compile and run both exhaustive verifiers")
    args = parser.parse_args()
    original_and_repairs()
    frontier()
    if args.all:
        exhaustive_replay()
