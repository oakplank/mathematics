"""Exact one-cutoff exclusion test for Erdős #295. See single-cutoff.md."""

from argparse import ArgumentParser
from fractions import Fraction
from math import floor, isqrt


def block_sum(first, last):
    if last - first < 32:
        return sum((Fraction(1, d) for d in range(first, last + 1)), Fraction())
    middle = (first + last) // 2
    return block_sum(first, middle) + block_sum(middle + 1, last)


def largest_digit(value):
    """Largest noninitial digit in the canonical finite continued fraction."""
    n, d = value.numerator, value.denominator
    n, d = d, n % d
    biggest = 0
    while d:
        digit, rem = divmod(n, d)
        biggest = max(biggest, digit)
        n, d = d, rem
    return biggest


def check(cutoff, terms, threshold=None):
    if cutoff < 2 or terms < 1:
        raise ValueError("positive length and cutoff >= 2 required")
    last = cutoff + terms - 1
    if threshold is None:
        threshold = 8 * last
    if threshold <= last:
        raise ValueError("threshold must exceed the block endpoint")
    alpha = block_sum(cutoff, last)
    slack = alpha - 1
    rows = []
    if slack < 0:
        return True, alpha, None, rows
    digit = largest_digit(alpha)
    tail_cost = Fraction(1, last) - Fraction(1, threshold)
    for r in range(min(terms, slack // tail_cost) + 1):
        budget = slack - r * tail_cost
        # t(t-1) <= 2 M² budget. All arithmetic rounds outward.
        bound = floor(2 * last**2 * budget)
        holes = min(terms, (1 + isqrt(1 + 4 * bound)) // 2)
        if holes < r:
            continue
        # Edit denominator, followed by one update per remaining tail.
        cap = last**holes * threshold**(holes - r)
        for remaining in range(r, 0, -1):
            if cap >= alpha.denominator:
                break
            cap = remaining * (digit + 2) * cap**3
        rows.append((r, holes, cap.bit_length(), cap < alpha.denominator))
    return all(row[-1] for row in rows), alpha, digit, rows


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cutoff", type=int)
    parser.add_argument("terms", type=int)
    parser.add_argument("--threshold", type=int)
    args = parser.parse_args()
    excluded, alpha, digit, rows = check(args.cutoff, args.terms, args.threshold)
    print(f"N={args.cutoff} length={args.terms} denominator_bits={alpha.denominator.bit_length()} largest_digit={digit}")
    for r, holes, bits, ruled_out in rows:
        print(f"tail_count={r} max_holes={holes} bound_bits={bits} excluded={ruled_out}")
    print("excluded" if excluded else "inconclusive")
