"""Independent small checks of the triple compatibility bound on eight points."""

from itertools import combinations
from random import Random

UNIVERSE = 255
TRIPLES = [s for s in range(256) if s.bit_count() == 3]
PARTS = [s for s in range(128) if s.bit_count() == 4]


def part(s):
    return min(s, UNIVERSE ^ s)


def compatibility(balanced):
    extensions = {}
    for s in TRIPLES:
        ext = [1 << i for i in range(8)
               if not (s >> i & 1) and part(s | (1 << i)) in balanced]
        if ext:
            extensions[s] = sum(ext)
    pairwise = {s: set() for s in extensions}
    for s, t in combinations(extensions, 2):
        if not (extensions[s] & ~t) or not (extensions[t] & ~s):
            continue
        if not (s & t):
            rest = UNIVERSE ^ (s | t)
            if any(part(s | (1 << i)) not in balanced for i in range(8) if rest >> i & 1):
                continue
        pairwise[s].add(t)
        pairwise[t].add(s)
    return pairwise


def find_clique(graph, target):
    def search(candidates, size):
        if size == 0:
            return []
        order = []
        remaining = candidates.copy()
        color = 0
        while remaining:
            color += 1
            free = remaining.copy()
            while free:
                v = min(free)
                order.append((v, color))
                remaining.remove(v)
                free.remove(v)
                free -= graph[v]
        for v, bound in reversed(order):
            if bound < size:
                break
            result = search(candidates & graph[v], size-1)
            if result is not None:
                return [v] + result
            candidates.remove(v)
        return None
    return search(set(graph), target)


def main():
    frontier = {part(7 | (1 << x)) for x in range(4, 8)}
    edges = {7} | {(1 << 3) | (1 << x) | (1 << y) for x, y in combinations(range(4, 8), 2)}
    for s, t in combinations(edges, 2):
        if not s & t:
            for x in range(8):
                if not ((s | t) >> x & 1) and part(s | (1 << x)) not in frontier:
                    raise ValueError("frontier should pass the disjoint-triple rule")
    graph = compatibility(frontier)
    if find_clique(graph, 4) is None or find_clique(graph, 5) is not None:
        raise ValueError("wrong clique bound on the published obstruction")
    print("Frontier forbids a clique of five, with a clique of four attained.")
    rng = Random(20261129)
    tests = [set(), set(PARTS), set(PARTS[:4]), set(PARTS[::3])]
    tests.extend(set(rng.sample(PARTS, rng.randrange(36))) for _ in range(996))
    unresolved = []
    for balanced in tests:
        witness = find_clique(compatibility(balanced), 8*len(balanced)//5 + 1)
        if witness is not None:
            unresolved.append((sorted(balanced), witness))
    print("Checked", len(tests), "families. Pairwise bound insufficient:", len(unresolved))
    for balanced, witness in unresolved[:4]:
        print("balanced", balanced, "triples", witness)
    if unresolved:
        raise ValueError("a sample exceeds the proved bound")


if __name__ == "__main__":
    main()
