"""Independent exact check using integer block sums and neighboring fractions."""

from argparse import ArgumentParser
from fractions import Fraction
from math import lcm


def integer_sum(lo, hi):
    common = lcm(*range(lo, hi + 1))
    return Fraction(sum(common // d for d in range(lo, hi + 1)), common)


def upper_gap(alpha, cap):
    """Distance to the first fraction above alpha of denominator at most cap."""
    assert 1 <= cap < alpha.denominator
    n, d = alpha.as_integer_ratio()
    p0, q0, p1, q1 = 0, 1, 1, 0
    while True:
        a, rem = divmod(n, d)
        if q0 + a * q1 > cap:
            break
        p0, q0, p1, q1 = p1, q1, p0 + a * p1, q0 + a * q1
        n, d = d, rem
    step = (cap - q0) // q1
    low, high = sorted((Fraction(p0 + step * p1, q0 + step * q1), Fraction(p1, q1)))
    # Verify the bracket directly. The search that produced it need not be trusted.
    assert low < alpha < high
    assert high.numerator * low.denominator - low.numerator * high.denominator == 1
    assert low.denominator + high.denominator > cap
    return high - alpha


def check(cutoff, terms, threshold=None):
    if cutoff < 2 or terms < 1:
        raise ValueError("positive length and cutoff >= 2 required")
    last = cutoff + terms - 1
    threshold = 8 * last if threshold is None else threshold
    if threshold <= last:
        raise ValueError("threshold must exceed the endpoint")
    alpha = integer_sum(cutoff, last)
    rows = []
    if alpha < 1:
        return True, rows
    for r in range(terms + 1):
        # The best list with r large terms replaces the r largest block
        # denominators with threshold+1,...,threshold+r.
        loss = integer_sum(last - r + 1, last) - integer_sum(threshold + 1, threshold + r)
        if loss > alpha - 1:
            break
        t = r
        while t < terms:
            # One more omission replaces last-t by at least last+t-r+1.
            step = Fraction(1, last - t) - Fraction(1, last + t - r + 1)
            if loss + step > alpha - 1:
                break
            t += 1
            loss += step
        cap = last**t * threshold**(t - r)
        for remaining in range(r, 0, -1):
            if cap >= alpha.denominator:
                break
            gap = upper_gap(alpha, cap)
            cap *= remaining // gap
        rows.append((r, t, cap.bit_length(), cap < alpha.denominator))
    return all(row[-1] for row in rows), rows


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("cutoff", type=int)
    p.add_argument("terms", type=int)
    p.add_argument("--threshold", type=int)
    args = p.parse_args()
    excluded, rows = check(args.cutoff, args.terms, args.threshold)
    print("tail count, maximum omissions, denominator cap bits, excluded")
    for row in rows:
        print(*row)
    print("excluded" if excluded else "inconclusive")
