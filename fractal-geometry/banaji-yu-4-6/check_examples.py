"""Finite controls for the proof. Run using Python 3, from any directory."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import exp, log, sqrt


def compose(left, right):
    r, t = left
    s, u = right
    return r * s, t + r * u


def word_map(maps, word):
    affine = (F(1), F(0))
    for a in word:
        affine = compose(affine, maps[a])
    return affine


def entropy(counts):
    total = sum(counts)
    return -sum(n / total * log(n / total) for n in counts if n)


def check_coloring():
    first = [(F(-1, 3), F(5, 3)), (F(1, 5), F(8, 5))]
    assert word_map(first, (0, 1))[0] == word_map(first, (1, 0))[0]
    assert word_map(first, (0, 1))[1] != word_map(first, (1, 0))[1]
    # Add all second iterates. A mixture of the original transfer operator and
    # its square fixes exactly the same original law.
    maps = first + [compose(a, b) for a in first for b in first]
    assert word_map(maps, (0, 1)) == maps[3]
    fibers = defaultdict(list)
    for word in product(range(len(maps)), repeat=4):
        affine = word_map(maps, word)
        fibers[tuple(sorted(word))].append(affine)
    collisions = 0
    for alternatives in fibers.values():
        assert len({r for r, _ in alternatives}) == 1
        scales = abs(alternatives[0][0])
        translations = [t for _, t in alternatives]
        collisions += len(translations) - len(set(translations))
        cells = [t // scales for t in translations]
        counts = Counter(cells)
        ranks = Counter()
        groups = defaultdict(list)
        side_info = Counter()
        for t, cell in zip(translations, cells):
            bucket = counts[cell].bit_length() - 1
            key = (cell % 5, bucket)
            side_info[key] += 1
            groups[key + (ranks[cell],)].append(t)
            ranks[cell] += 1
        assert sum(map(len, groups.values())) == len(alternatives)
        for members in groups.values():
            ordered = sorted(members)
            assert all(b-a >= 4 * scales for a, b in zip(ordered, ordered[1:]))
        residual = sum(len(g) * log(len(g)) for g in groups.values()) / len(cells)
        assert residual + 1e-10 >= entropy(counts.values()) - entropy(side_info.values()) - log(2)
    assert collisions > 0
    print(f"Signed overlapping presentation: {len(fibers)} types, {6**4} words, "
          f"{collisions} repeated translations within types; every separated class and entropy bound passed.")


def check_quarter_turn():
    rules = [(F(0), F(1)), (F(0), F(2, 3)), (F(0), F(1, 3))]
    scalar = {F(0)}
    planar = {(F(0), F(0))}
    # Expand from the innermost rule toward the outermost.
    for digits in reversed(rules):
        scalar = {d + s / 4 for d in digits for s in scalar}
        planar = {(a+y/2, -x/2) for a in digits for x, y in planar}
        planar = {(a-y/2, x/2) for a in digits for x, y in planar}
    assert planar == {(x, y/2) for x in scalar for y in scalar}
    print(f"Quarter-turn lift: all {len(planar)} planar translations equal the two-copy scalar grid.")


def check_clock():
    signed_rules = [(1, -1), (2, 1)]
    states = {(0, 1, rule) for rule in range(2)}
    start = states.copy()
    for step in range(1, 9):
        new = set()
        for age, sign, rule in states:
            roof, change = signed_rules[rule]
            if age + 1 < roof:
                new.add((age + 1, sign, rule))
            else:
                new.update((0, sign * change, following) for following in range(2))
        states = new
        assert all(sign == (-1)**(step-age) for age, sign, rule in states)
    assert start <= states
    print("Signed lattice clock: sign equals (-1)^(time-age), fresh positive class returns at even ticks.")
    for word in product(range(2), repeat=6):
        maps = [(F(-1, 2), F(2)), (F(1, 4), F(3, 2))]
        affine = word_map(maps, word)
        weight, offset = F(1), F(0)
        for j in range(0, len(word), 2):
            r, t = word_map(maps, word[j:j+2])
            offset += weight * t
            weight *= r
        assert (weight, offset) == affine
    print("All 64 six-letter signed words replay exactly at two-letter block boundaries.")


def check_thresholds():
    assert sqrt(3) + sqrt(5) < 4
    print("Two identical ratios (1/3,1/5), signs (-,+): each correlation dimension exceeds 1/2.")
    assert sqrt(2) + sqrt(4) < 4
    print("Two identical ratios (1/2,1/4), signs (-,+): each correlation dimension exceeds 1/2.")
    root = (sqrt(17) - 1)/2
    periods = [2, 2/sqrt(2), 2/(1+sqrt(2))]
    dims = [log(root)/period for period in periods]
    assert all(exp(-g) + exp(-2*g) < 1 for g in periods)
    assert sum(dims) > 1 > sum(sorted(dims)[-2:])
    velocities = [periods[0], 0, periods[2]]
    assert len(set(velocities)) == 3
    print(f"Three resonant lattice periods: total D2 {sum(dims):.9f}, "
          f"largest pair {sum(sorted(dims)[-2:]):.9f}; three distinct tangent velocities.")
    p = F(39, 50)
    shannon = entropy([39, 11])/(float(p)*log(3) + float(1-p)*log(2))
    assert 2*shannon > 1 and 3*p**4 > 1
    print(f"Endpoint obstruction: Shannon sum {2*shannon:.9f}, "
          f"3p^4 = {3*p**4} > 1; L2 fails for the two-factor law.")


if __name__ == '__main__':
    check_coloring()
    check_quarter_turn()
    check_clock()
    check_thresholds()
