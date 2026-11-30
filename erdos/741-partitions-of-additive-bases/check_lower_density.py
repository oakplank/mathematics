"""Exact finite controls for the lower-density partition argument. Run with Python 3."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product


def sums_through(values, bound):
    return {a + b for a, b in combinations_with_replacement(values, 2) if a + b <= bound}


def check_exact_mean(values, bound, p):
    # First compute the true expectations from full colorings at every cutoff.
    observed = [Fraction(0) for _ in range(bound + 1)]
    for colors in product((False, True), repeat=len(values)):
        red = [a for a, color in zip(values, colors) if color]
        weight = p ** len(red) * (1 - p) ** (len(values) - len(red))
        for n in sums_through(red, bound):
            observed[n] += weight

    values_set = set(values)
    for n in range(bound + 1):
        diagonal = int(n % 2 == 0 and n // 2 in values_set)
        off_diagonal = sum(a < n - a and n - a in values_set for a in values)
        claimed = 1 - (1 - p) ** diagonal * (1 - p**2) ** off_diagonal
        assert observed[n] == claimed, (values, n, p, observed[n], claimed)


def check_digit_basis():
    for m in range(1, 8):
        d = [sum(bit * 4**i for i, bit in enumerate(bits)) for bits in product((0, 1), repeat=m)]
        e = [2 * a for a in d]
        bound = 4**m - 1
        cross = Counter(a + b for a in d for b in e)
        assert len(cross) == bound + 1 and set(cross.values()) == {1}
        assert len(sums_through(d, bound)) == 3**m
        assert len(sums_through(e, bound)) <= 3**m
        if m <= 3:
            values = sorted(set(d + e))
            for colors in product((False, True), repeat=len(values)):
                red = {a for a, color in zip(values, colors) if color}
                cross_count = len(red.intersection(d)) * len(red.intersection(e))
                actual = len(sums_through(red, bound))
                assert cross_count <= actual <= cross_count + 2 * 3**m


def check_dense_basis():
    values = {2, 3}
    for k in range(1, 7):
        q = 5 ** (k - 1)
        center = 4 * q
        block = set(range(5 * q, 6 * q))
        values |= {center} | block | set(range(10 * q - 1, 15 * q + 1))
        # Check every candidate partner for every target. It suffices to look
        # below its half, since each representation is unordered.
        for n in range(9 * q, 10 * q):
            pairs = [a for a in range(2, n // 2 + 1) if a in values and n - a in values]
            assert pairs == [center] and n - center in block


def check_threshold_construction():
    # Different grid widths include cases where the width does not divide M.
    for m, k in ((10, 1), (100, 2), (103, 4), (1007, 11)):
        t = m // k
        anchors = set(range(4 * m, 4 * m + k))
        grid = set(range(5 * m, 5 * m + k * t, k))
        old = set(range(3 * m // 5 + 1))
        targets = set(range(9 * m, 9 * m + k * t))
        all_pairs = Counter(a + b for a, b in combinations_with_replacement(old | anchors | grid, 2))
        assert all(all_pairs[n] == 1 for n in targets)
        assert {a + b for a in anchors for b in grid} == targets
        red_grid = sorted(grid)[::3]
        before = sums_through(old | set(red_grid), 10 * m - 1)
        after = sums_through(old | anchors | set(red_grid), 10 * m - 1)
        assert len((after - before) & targets) == k * len(red_grid)


def check_failed_random_partition():
    for x, k in ((2, 4), (7, 5), (12, 6), (20, 11)):
        length = 4 * (x + 1)
        period = k * length
        bound = 2 * period - 1
        anchors = {s * length - shift for s in range(1, k) for shift in (0, x + 1)}
        lower = set(range(x + 1, length))
        upper = set(range(period, period + length))
        stage = set(range(x + 1)) | lower | upper | anchors
        assert sums_through(stage, bound) == set(range(bound + 1))
        eligible = sums_through(stage - anchors, bound)
        assert all(n % period < 2 * length - 1 for n in eligible)
        for color in (0, 1):
            a = {s * length for s in range(1, k) if s % 2 == color}
            a |= {n for n in lower if n % 2 == color}
            represented = sums_through(a, bound)
            for s in range(4, k + 1):
                assert 16 * sum(n < s * length for n in represented) >= s * length


def check_disjoint_target_tuples():
    """Replay the choices before coloring; allow the second target to repeat."""
    values = list(range(11))
    targets = range(6, 15)
    all_pairs = {
        n: [(a, n-a) for a in values if a <= n-a <= values[-1]]
        for n in targets
    }
    fixed = {n: pairs[:4] for n, pairs in all_pairs.items()}
    assert all(len(pairs) == 4 for pairs in fixed.values())
    saw_diagonal = saw_repeat = saw_rejection = False
    total = 0
    for first in targets:
        selected = fixed[first][:2]
        used = {a for pair in selected for a in pair}
        for second in targets:
            available = [pair for pair in fixed[second] if used.isdisjoint(pair)]
            if len(available) < 2:
                saw_rejection = True
                continue
            chosen = selected + available[:2]
            distinct = {a for pair in chosen for a in pair}
            assert len(distinct) == sum(len(set(pair)) for pair in chosen)
            diagonal = sum(a == b for a, b in chosen)
            saw_diagonal |= diagonal > 0
            saw_repeat |= first == second
            misses = misses_chosen = 0
            for mask in range(1 << len(values)):
                def red(pair):
                    a, b = pair
                    return mask & (1 << a) and mask & (1 << b)
                misses_chosen += not any(red(pair) for pair in chosen)
                misses += not any(red(pair) for pair in all_pairs[first] + all_pairs[second])
            exact = Fraction(1, 2)**diagonal * Fraction(3, 4)**(4-diagonal)
            assert Fraction(misses_chosen, 1 << len(values)) == exact
            assert misses <= misses_chosen
            total += 1
    assert saw_diagonal and saw_repeat and saw_rejection
    print(f"All colorings of 11 inputs checked for {total} admissible target pairs.")


if __name__ == '__main__':
    for values in ([], [0], [1, 3, 4, 7, 12], [0, 1, 2, 5, 8, 9, 10, 13, 14]):
        for p in (Fraction(1, 2), Fraction(1, 3), Fraction(4, 5)):
            check_exact_mean(values, 30, p)
    check_digit_basis()
    check_dense_basis()
    check_threshold_construction()
    check_failed_random_partition()
    check_disjoint_target_tuples()
    print('Exact means, seven digital levels, six dense basis stages, four threshold stages, and four random-partition counterexample stages passed.')
