"""Exact continued-fraction certificate for the first harmonic crossing."""

import argparse
from fractions import Fraction
from math import isqrt


def hyperbolic_bounds(limit):
    # B = 6e/(e^2-1) decreases with e. The factorial series tail is <1/m!.
    fac = partial = 1
    m = 0
    while fac <= 10_000 * limit**2:
        m += 1
        fac *= m
        partial = m * partial + 1

    def value(s):
        return Fraction(6 * s * fac, s * s - fac * fac)

    low, high = value(partial + 1), value(partial)
    assert 100 * limit**2 * (high - low) < 1
    return low, high


def convergents(value, limit):
    x, y = value.as_integer_ratio()
    u_prev, u, v_prev, v = 0, 1, 1, 0
    while y:
        digit, remainder = divmod(x, y)
        u_prev, u = u, digit * u + u_prev
        v_prev, v = v, digit * v + v_prev
        if v > limit:
            return
        yield u, v
        x, y = y, remainder


def square_candidates(low, limit):
    counted = candidates = 0
    remaining = []
    for u, v in convergents(low, limit):
        counted += 1
        error_num = v * (v * low.numerator - u * low.denominator)
        if error_num <= 0:
            continue
        # 1/16 < d^2 v^2 (low - u/v) < 3/8. Keep equality at the upper end.
        start = 1 + isqrt(low.denominator // (16 * error_num))
        stop = min(limit // v, isqrt(3 * low.denominator // (8 * error_num)))
        for d in range(start, stop + 1):
            candidates += 1
            square = d * v
            if d * u % 4 != 3 or isqrt(square) ** 2 != square or square % 2 != 1:
                continue
            j = (d * u - 1) // 2
            if not 3 <= j <= limit:
                continue
            remaining.append((j, isqrt(square)))
    return counted, candidates, remaining


def check(digits):
    # Test three positive cases, including nontrivial reduction by 9. Compare
    # all small cases against direct enumeration, independent of convergents.
    for odd_index, g in [(101, 9), (103, 9), (13, 3)]:
        target = Fraction(2 * odd_index + 1, g * g) + Fraction(1, 5 * g**4)
        _, _, reconstructed = square_candidates(target, 1100)
        brute = []
        for odd in range(1, isqrt(1100) + 1, 2):
            j_floor = (target.numerator * odd**2 // target.denominator - 1) // 2
            for j in range(max(3, j_floor - 1), min(1100, j_floor + 1) + 1):
                error = odd**4 * target - (2 * j + 1) * odd**2
                if j % 2 and Fraction(1, 16) < error < Fraction(3, 8):
                    brute.append((j, odd))
        assert (odd_index, g) in brute and sorted(brute) == sorted(reconstructed)
    limit = 10**digits
    low, _ = hyperbolic_bounds(limit)
    counted, candidates, remaining = square_candidates(low, limit)
    print(f'3 positive controls matched brute force; j <= 10^{digits}: '
          f'{counted} convergents, {candidates} multipliers, {len(remaining)} admissible squares')
    for pair in remaining:
        print(pair)
    assert not remaining


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--digits', type=int, default=1000)
    args = parser.parse_args()
    if args.digits < 1:
        parser.error('digits must be positive')
    check(args.digits)
