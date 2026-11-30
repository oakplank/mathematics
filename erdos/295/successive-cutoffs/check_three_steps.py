"""Exact, independent controls for the private three-step referee report."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, lcm, prod


def mass(denominators):
    return sum((F(1, d) for d in denominators), F(0))


def find_sum(residual, cutoff, count):
    """Find one increasing expansion of this exact length, with no height cap."""
    if count == 1:
        if residual.numerator == 1 and residual.denominator >= cutoff:
            return (residual.denominator,)
        return None

    # If d comes first, 1/d < residual <= count/d.
    lower = max(cutoff, residual.denominator // residual.numerator + 1)
    upper = count * residual.denominator // residual.numerator
    for d in range(lower, upper + 1):
        if mass(range(d, d + count)) < residual:
            break
        rest = find_sum(residual - F(1, d), d + 1, count - 1)
        if rest is not None:
            return (d,) + rest
    return None


def verify_minimum(cutoff, length):
    for count in range(1, length):
        assert find_sum(F(1), cutoff, count) is None
    witness = find_sum(F(1), cutoff, length)
    assert witness and min(witness) >= cutoff and mass(witness) == 1
    assert len(witness) == len(set(witness)) == length
    return witness


def quartets(terms, endpoint):
    scale = lcm(2 * endpoint, *terms)
    target = 3 * scale // (2 * endpoint)
    return [row for row in combinations(terms, 4)
            if sum(scale // d for d in row) == target]


def raw_edit(n, source, left, right):
    removed = set(left + right)
    assert len(left) == len(right) == 4
    assert len(source) == len(set(source)) and min(source) >= n + 3
    assert len(removed) == 8 and removed <= set(source) and mass(source) == 1
    assert mass(left) == F(3, 2 * n) and mass(right) == F(3, 2 * (n + 2))
    # Keep multiplicity when the cubic is already present.
    result = Counter(d for d in source if d not in removed)
    result.update((n, n + 1, n + 2, n * (n + 1) * (n + 2)))
    assert min(result) == n and mass(result.elements()) == 1
    assert result.total() == len(source) - 4
    return result


def optimal_source():
    other = verify_minimum(7, 13)
    verify_minimum(4, 8)
    source = (7, 8, 9, 10, 11, 12, 14, 15, 18, 22, 24, 28, 33)
    left, right = quartets(source, 4), quartets(source, 6)
    edits = [(a, b) for a in left for b in right if set(a).isdisjoint(b)]
    assert edits == [((7, 8, 14, 28), (11, 12, 22, 33))]
    result = raw_edit(4, source, *edits[0])
    assert sorted(result.elements()) == [4, 5, 6, 9, 10, 15, 18, 24, 120]
    assert len(quartets(other, 4)) == 2 and quartets(other, 6) == []
    print("k(7)-k(4)=13-8=5. Two shortest sources allow 1 and 0 edits.")
    print("The successful edit gives", sorted(result))


def occupied_cubic():
    n = 5
    core = (9, 12, 14, 15, 18, 20, 30)
    left, right = (8, 10, 16, 80), (11, 21, 22, 33)
    source = core + left + right + (105, 210)
    edited = raw_edit(n, source, left, right)
    low = {d for d in edited if d <= 30}
    high = list(sorted(d for d in edited.elements() if d > 30))
    assert high == [105, 210, 210] and 105 > 30 * len(high)
    assert mass(high) == F(2, 105) < F(1, 30)
    # Even 210 merges to 105. Odd 105 splits as 2/105 = 1/53 + 1/5565.
    after_even = [105, 105]
    after_odd = [53, 5565]
    assert mass(high) == mass(after_even) == mass(after_odd)
    assert min(after_odd) > max(low)
    result = low.union(after_odd)
    assert len(source) == 17 and len(result) == 12 and min(result) == n
    assert mass(result) == 1
    verify_minimum(5, 10)
    verify_minimum(8, 15)
    print("The planted cutoff-8 list goes from 17 to 12 terms. "
          "Its high tail ends at (53, 5565). The actual minima are 15 and 10.")


def occupancy_control():
    # Six successive pairs of equally ranked primes in the two residue classes.
    is_prime = bytearray([1]) * 41222
    is_prime[:2] = bytes(2)
    for f in range(2, isqrt(len(is_prime) - 1) + 1):
        if is_prime[f]:
            multiples = range(f * f, len(is_prime), f)
            is_prime[f * f::f] = bytes(len(multiples))
    per_class = [[p for p in range(r, len(is_prime), 3) if is_prime[p]]
                 for r in (1, 2)]
    pairs = list(zip(*per_class))[2144:2150]
    primes = [p for pair in pairs for p in pair]
    assert len(pairs) == 6 and 100 * max(primes) < 101 * min(primes)

    tables = defaultdict(Counter)
    total_residues = 0
    for states in product(range(4), repeat=6):
        # States mean neither, p only, q only, and both. The weight counts
        # ordinary residue classes in the full CRT period, without sampling.
        weight = prod(((p - 1) * (q - 1), q - 1, p - 1, 1)[state]
                      for (p, q), state in zip(pairs, states))
        total_residues += weight
        occupancy = tuple((0, 1, 1, 2)[state] for state in states)
        singletons = [j for j, count in enumerate(occupancy) if count == 1]
        if len(singletons) < 4:
            continue
        i, j, k, h = singletons[:4]
        # Row choice uses only occupancies. Test the actual restored residues.
        labels = {x: pairs[x][states[x] - 1] for x in (i, j, k, h)}
        hits = ((labels[i] + labels[j]) % 3 == 0,
                (labels[k] + labels[h]) % 3 == 0)
        tables[occupancy][hits] += weight
    assert total_residues == prod(primes) and len(tables) == 73
    for counts in tables.values():
        total = counts.total()
        first = counts[True, False] + counts[True, True]
        second = counts[False, True] + counts[True, True]
        assert 3 * min(first, second) >= total
        assert counts[True, True] * total == first * second
    print("Conditional CRT parity and independence passed in all 73 eligible strata.")


def obstruction_control():
    # The previously certified minima give k(7)-k(5)=3. All five-term
    # candidates in the whole band fail, even before occupancy is considered.
    assert all(mass(row) != mass((5, 6)) for row in combinations(range(7, 16), 5))

    # At this same (large) cutoff for both band tests, the prime certificate
    # forbids every row through 3n. An explicit row works below 3.007n.
    p = 5_516_494_483
    assert p % 2 and all(p % f for f in range(3, isqrt(p) + 1, 2))
    n, m = 2 * p, 2 * p + 1
    assert p > 244 * 2**4
    t = (999, 1001, 1003)
    assert all(m % d == 0 for d in t)
    row = (3 * p, 6 * p) + tuple(m * sum(t) // d for d in t)
    assert len(set(row)) == 5 and min(row) >= n + 2
    assert mass(row) == mass((n, m)) and 3000 * n < 1000 * max(row) < 3007 * n
    print(f"At n={n}, the prime certificate excludes [n+2,3n]. "
          f"The verified row below 3.007n is {row}.")


if __name__ == "__main__":
    optimal_source()
    occupied_cubic()
    occupancy_control()
    obstruction_control()
