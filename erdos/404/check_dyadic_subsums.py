"""Exact finite controls for the dyadic factorial subsum proof. Standard library."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import factorial


def v2(x):
    return (x & -x).bit_length() - 1


def subset_counts(weights, modulus):
    counts = Counter({0: 1})
    for weight in weights:
        counts += Counter({(x + weight) % modulus: y for x, y in counts.items()})
    return counts


def local_check(n, s):
    b = v2(factorial(n))
    modulus = 1 << s
    weights = []
    value = factorial(n) >> b
    j = 0
    while value % modulus:
        weights.append(value % modulus)
        j += 1
        value *= n + j
    tail = subset_counts(weights, modulus)
    missing = set(range(s)) - {v2(x) for x in weights}
    assert len(missing) == s - len(weights) // 2

    # Sharp positive control. Each missing Fourier order gets its own bit.
    repaired = subset_counts(weights + [1 << t for t in missing], modulus)
    assert len(repaired) == modulus and len(set(repaired.values())) == 1

    # Use literal prefixes and independent integer convolution on every parent.
    prefix_counts = subset_counts([factorial(i) for i in range(1, n)], 1 << (b+s))
    parents = defaultdict(Counter)
    for residue, count in prefix_counts.items():
        parents[residue % (1 << b)][residue >> b] += count
    nonuniform = 0
    for shifts in parents.values():
        multiplicity = sum(shifts.values())
        children = Counter()
        for shift, ways in shifts.items():
            for x, tail_ways in tail.items():
                children[(shift + x) % modulus] += ways * tail_ways
        least = min(children.values()) if len(children) == modulus else 0
        gap = Fraction(multiplicity) - Fraction(least * modulus, 1 << len(weights))
        if gap == 0:
            assert multiplicity % (1 << len(missing)) == 0
        else:
            assert gap >= Fraction(1, 1 << max(0, len(weights)-s))
            nonuniform += 1
    assert nonuniform
    return len(weights), len(missing), len(parents), nonuniform


def support_check():
    previous_r = previous_c = Fraction(1)
    for k in range(1, 17):
        modulus = 1 << k
        weights = []
        n = 1
        while factorial(n) % modulus:
            weights.append(factorial(n))
            n += 1
        counts = subset_counts(weights, modulus)
        total = 1 << len(weights)
        r = Fraction(len(counts), modulus)
        c = Fraction(modulus * sum(j*j for j in counts.values()), total*total)
        assert r <= previous_r and c >= previous_c and r*c >= 1
        if k <= 7:
            direct = [0]
            for weight in weights:
                direct += [x + weight for x in direct]
            assert Counter(x % modulus for x in direct) == counts
        previous_r, previous_c = r, c
    # Durfee's Conjecture 11.44 discussion quotes this independent exact value
    # to four places. Round the rational using integer arithmetic.
    assert round(10_000*c) == 30_623
    print(f"k={k}, represented={len(counts)}/{modulus}, collision={c}")


if __name__ == "__main__":
    assert 16**48 > 2**16 * 15**45
    for n, s in [(4, 4), (6, 6), (8, 8), (12, 7), (14, 5)]:
        values = local_check(n, s)
        print(f"n={n}, s={s}: tail length, missing orders, parents, nonuniform = {values}")
    support_check()
