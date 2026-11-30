"""Finite checks for the reduced-word density argument. Run with Python 3."""

from collections import Counter
from fractions import Fraction
from math import comb, factorial, prod


def valuation(n):
    return (n & -n).bit_length() - 1 if n else float("inf")


def weight_jets(end, x):
    """Return the first three Taylor coefficients of pi_j(X)/(X+2), 2 <= j < end."""
    rows = []
    value, first, second = x + 1, 1, 0
    for j in range(2, end):
        rows.append((value, first, second))
        factor = x + j + 1
        value, first, second = value*factor, first*factor + value, second*factor + first
    return rows


def subset_jets(rows, constant):
    words = [(constant, 0, 0)]
    for value, first, second in rows:
        words.extend([(a + value, b + first, c + second) for a, b, c in words])
    return words


def value(mask, end, x):
    """Independent evaluator. Form the original word then divide at x."""
    original = x + 2
    for j in range(2, end):
        if mask & (1 << (j - 2)):
            original += prod(range(x + 1, x + j + 1))
    if x == -2:
        return 1 - sum(factorial(j - 2) for j in range(2, end)
                       if mask & (1 << (j - 2)))
    reduced, remainder = divmod(original, x + 2)
    assert remainder == 0
    return reduced


def direct_jets(mask, end, x):
    """Independent coefficients from the defining product with one or two factors removed."""
    first, second = 0, 0
    for j in range(2, end):
        if mask & (1 << (j - 2)):
            factors = [x + i for i in range(1, j + 1) if i != 2]
            for a in range(len(factors)):
                omit_one = factors[:a] + factors[a+1:]
                first += prod(omit_one)
                second += sum(prod(omit_one[:b] + omit_one[b+1:]) for b in range(a, len(omit_one)))
    return value(mask, end, x), first, second


def anchors():
    count = high = edge = curvature = 0
    assert {value(mask, 4, -4) for mask in range(4)} == {-2, 1, 4}
    for x in (0, 2, 4, 6, 14, 16, 18, 30, 46, 62, 94, 126, 190):
        end = 16
        t = valuation(x + 2)
        for mask, (a, b, c) in enumerate(subset_jets(weight_jets(end, x), 1)):
            count += 1
            if mask in (0, 1, 2, 3, 0x1555, 0x3773, (1 << (end - 2)) - 1):
                assert direct_jets(mask, end, x) == (a, b, c)
            if a % 8 == 0 and b % 4 == 0:
                assert c % 2 == 1
                curvature += 1
            if valuation(a * (x + 2)) >= 3*t + 1 and valuation(b) > t:
                assert c % 2 == 1
                if high < 16:
                    assert direct_jets(mask, end, x) == (a, b, c)
                high += 1
            if valuation(a * (x + 2)) == 3*t and valuation(b) > t:
                edge += 1
    assert curvature and high and edge
    print(f"Curvature: {count} words and starts, {curvature} reduced anchor cases, "
          f"{high} high-derivative witnesses, "
          f"{edge} cases at the excluded valuation boundary.")


def stopping_indices():
    total = overshoots = 0
    for K in (5, 7, 9):
        base = 1 << K
        for a in range(0, base - 2, 2):
            n = base - a
            t = valuation(a + 2)
            threshold = n - 1 + a.bit_count() - t
            assert 0 <= threshold <= base - t
            for lift in (0, 1, 2, 3, 7):
                x = a + lift * base
                vs = sum(valuation(x + j) for j in range(1, n + 1) if j != 2)
                assert vs == threshold + valuation(lift + 1)
                overshoots += vs > threshold
                # A nonconsecutive tail with a hole must vanish at the barrier.
                if n <= 32:
                    mask = 1 | (1 << (n - 2)) | (1 << n)
                    assert (value(mask, n + 3, x) - value(1, n, x)) % (1 << threshold) == 0
                total += 1
        two = Fraction(2)
        expected = sum(two ** (valuation(a+2) - a.bit_count()) for a in range(0, base-2, 2))/base
        predicted = sum(two**(-j) * Fraction(3, 4)**(K-j-1) for j in range(1, K))
        assert expected == predicted and expected <= 4 * Fraction(3, 4)**K
    print(f"Stopping indices: {total} class lifts, {overshoots} strict valuation overshoots.")


def low_root_classes():
    classes = further_lifts = possible_miss = max_slope = 0
    for end, K in ((9, 5), (10, 7), (11, 8)):
        roots_per_word = {}
        for a in range(0, 1 << K, 2):
            for mask, (constant, first, _) in enumerate(subset_jets(weight_jets(end, a), 1)):
                slope = valuation(first)
                if slope >= K:
                    continue
                if K <= valuation(constant) < K + slope:
                    possible_miss += 1
                if valuation(constant) < K + slope:
                    continue
                roots_per_word[mask] = roots_per_word.get(mask, 0) + 1
                modulus = 1 << (K + slope)
                residues = set()
                for lift in range(8):
                    x = a + (lift << K)
                    quotient, remainder = divmod(value(mask, end, x), modulus)
                    assert remainder == 0
                    residues.add(quotient % 8)
                    further_lifts += 1
                assert len(residues) == 8
                max_slope = max(max_slope, slope)
                classes += 1
        for mask, count in roots_per_word.items():
            # Highest chosen j gives degree j-1 in the reduced polynomial.
            assert count <= mask.bit_length()
    assert classes and max_slope >= 2 and possible_miss
    print(f"Low-slope roots: {classes} word/classes, {further_lifts} lifts, largest slope "
          f"{max_slope}, {possible_miss} cases excluded by the stronger congruence.")


def coarse_windows():
    parents = suffixes = nonempty = holes = tested_lifts = 0
    for n, N, B in ((14, 17, 7), (18, 21, 7), (18, 24, 7)):
        # Use small B and check the local inequalities directly on each ball.
        tn, tN = n - B, N - B
        d = tn - 1
        lift_count = 1 << (N - n)
        representatives = range(0, 1 << d, 2) if n == 14 else range(14, 1 << d, 32)
        for x in representatives:
            rows = weight_jets(N + 1, x)
            m = max(valuation(x+i) for i in range(1, N+1))
            Vn, VN = valuation(rows[n-2][0]), valuation(rows[N-2][0])
            if d <= max(1, m) or VN > 2*tn - 2:
                continue
            tails = rows[n-2:N-2]
            if any(valuation(b) < tn or c % 2 for _, b, c in tails):
                continue
            child_additions = subset_jets(tails, 0)
            parent_rows = subset_jets(rows[:n-2], 1)
            eligible = [(mask, a, b) for mask, (a,b,c) in enumerate(parent_rows)
                        if valuation(a) >= Vn and valuation(b) >= tn and c % 2]
            if not eligible:
                continue
            lifted = [weight_jets(N, x + (i << d)) for i in range(lift_count)]
            rank = len({valuation(a) for a, _, _ in tails if valuation(a) < VN})
            assert rank >= (N-n-1)//2
            for mask, a, _ in eligible:
                parents += 1
                live = [i for i,(v,_,_) in enumerate(child_additions) if (v+a) % (1 << VN) == 0]
                assert len(live) <= (1 << (N-n-rank))
                for ext in live:
                    suffixes += 1
                    full = mask | (ext << (n - 2))
                    holes += bool(full and ((full & (full+1)) != 0))
                    qualifying = 0
                    first_at_representative = sum(rows[bit][1] for bit in range(N-2)
                                                  if full & (1 << bit))
                    for j, lift_rows in enumerate(lifted):
                        xx = x + (j << d)
                        selected = [row for bit,row in enumerate(lift_rows) if full & (1 << bit)]
                        assert value(full, N, xx) % (1 << VN) == 0
                        seen_first = sum(row[1] for row in selected)
                        seen_second = sum(row[2] for row in selected)
                        assert seen_second % 2
                        if j:
                            assert valuation(seen_first - first_at_representative) == d + valuation(j) + 1
                        qualifying += seen_first % (1 << tN) == 0
                        tested_lifts += 1
                    # The derivative gains one valuation bit. Exactly one of the
                    # 2^(N-n) lifts meets the new threshold when alignment permits.
                    assert qualifying <= 1
                    nonempty += bool(qualifying)
    assert parents and suffixes and nonempty and holes
    print(f"Coarse windows: {parents} parents, {suffixes} live suffixes, {nonempty} with a "
          f"qualifying lift, {holes} words with holes, {tested_lifts} exact lift checks.")


def digit_counts():
    # Count the actual parameter classes before using the entropy bound.
    for depth in range(2, 17):
        exceptional = (1 << depth) - 2
        counts = Counter(a.bit_count() - valuation(a + 2)
                         for a in range(0, 1 << depth, 2) if a != exceptional)
        expected = {weight: comb(depth - 1, weight + 2)
                    for weight in range(-1, depth - 2)}
        assert counts == expected
        for a in range(0, exceptional, 2):
            assert a.bit_count() - valuation(a + 2) == (a + 2).bit_count() - 2

    # On each fixed low-bit class, translation permutes the free upper bits.
    # Compare the entire distribution. This also tests the exceptional low class.
    cylinders = 0
    for depth in range(2, 13):
        modulus = 1 << depth
        for fixed in range(1, depth):
            step = 1 << fixed
            expected = {weight: comb(depth-fixed, weight)
                        for weight in range(depth-fixed+1)}
            for low in range(0, step, 2):
                high_weights = Counter((((a+2) % modulus) >> fixed).bit_count()
                                       for a in range(low, modulus, step))
                assert high_weights == expected
                cylinders += 1
    assert 2**254 > 3**160
    assert 23**21 < 2**11 * 16**21
    assert 2**5 * 39**21 < 46**21
    assert (1 + Fraction(11, 21)) * Fraction(5, 32) == Fraction(5, 21)
    print(f"Binary digit counts agree through depth 16 and on {cylinders} fixed classes."
          " The exponent comparisons passed.")


if __name__ == "__main__":
    anchors()
    stopping_indices()
    low_root_classes()
    coarse_windows()
    digit_counts()
