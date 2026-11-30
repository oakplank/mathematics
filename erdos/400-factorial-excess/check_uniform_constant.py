"""Exact finite certificate for the uniform two-factorial excess coefficient.

Uses only integer arithmetic and Python's standard library. For an excess r
and total m=n+r the required binomial denominator is (n+1)...(n+r).
Kummer's borrow test checks divisibility without constructing factorials.
"""

from collections import Counter
from math import comb, isqrt, prod


REFERENCE_N = 524928
REFERENCE_R = 22
TAIL_START = 128


def floor_root(value, degree):
    low = 0
    high = 1 << ((value.bit_length() + degree - 1) // degree)
    while high - low > 1:
        middle = (high + low) // 2
        if middle**degree <= value:
            low = middle
        else:
            high = middle
    return low


def search_ranges():
    # The r+1 consecutive integers contain as many factors of two as (r+1)!.
    # Farhi's row lcm bound requires 2^v2((r+1)!) <= n+r+1. Also r<=n.
    for r in range(1, TAIL_START):
        v2 = r + 1 - (r + 1).bit_count()
        low = max(2, r, (1 << v2) - r - 1)
        high = floor_root(REFERENCE_N**r, REFERENCE_R)
        if low <= high:
            yield r, low, high


def primes_through(limit):
    primes = []
    for p in range(2, limit + 1):
        if all(p % q for q in primes if q * q <= p):
            primes.append(p)
    return primes


def factor_window(n, r, primes):
    exponents = Counter()
    for value in range(n + 1, n + r + 1):
        remaining = value
        for p in primes:
            if p * p > remaining:
                break
            while remaining % p == 0:
                exponents[p] += 1
                remaining //= p
        if remaining > 1:
            exponents[remaining] += 1
    return exponents


def row_constraints(n, r, primes):
    m = n + r
    constraints = []
    for p, required in sorted(factor_window(n, r, primes).items()):
        levels = []
        power = p
        while power <= m:
            residue = m % power
            # If the last digits of m are all p-1 a borrow is impossible.
            if residue < power - 1:
                levels.append((power, residue))
            power *= p
        if len(levels) < required:
            return None
        constraints.append((p, required, levels))
    return constraints


def row_witnesses(n, r, constraints):
    m = n + r
    v2 = next((v for p, v, _ in constraints if p == 2), 0)
    binary_min = m.bit_count() + v2
    odd_constraints = [(v, levels) for p, v, levels in constraints if p != 2]
    for a in range(r, m // 2 + 1):
        if a.bit_count() + (m - a).bit_count() < binary_min:
            continue
        if all(
            sum(a % power > residue for power, residue in levels) >= v
            for v, levels in odd_constraints
        ):
            yield a


def main():
    # For r>=128 the coarse bound gives n >= 2^r/(r+1) - (r+1).
    # 2^r > [2(r+1)]^10 follows by induction from these exact checks.
    r0 = TAIL_START
    assert (1 << r0) > (2 * (r0 + 1))**10
    assert 2 * (r0 + 1)**10 > (r0 + 2)**10
    # Thus n > 2^(.9r), which already gives n^22 > 524928^r.
    assert 2**(9 * REFERENCE_R) > REFERENCE_N**10

    ranges = list(search_ranges())
    primes = primes_through(isqrt(max(hi + r for r, _, hi in ranges)))
    candidate_count = 0
    passed_count = 0
    solutions = []
    for r, low, high in ranges:
        passed = 0
        for n in range(low, high + 1):
            candidate_count += 1
            constraints = row_constraints(n, r, primes)
            if constraints is None:
                continue
            passed += 1
            solutions.extend((n, r, a, n + r - a) for a in row_witnesses(n, r, constraints))
        print(f"r={r:2d}  n={low}..{high}  rows passing prime bounds={passed}")
        passed_count += passed

    # Independent exact controls at small inputs, including positive cases.
    for n in range(2, 37):
        for r in range(1, n + 1):
            m = n + r
            denominator = prod(range(n + 1, m + 1))
            direct = [a for a in range(r, m // 2 + 1) if comb(m, a) % denominator == 0]
            constraints = row_constraints(n, r, primes)
            actual = [] if constraints is None else list(row_witnesses(n, r, constraints))
            assert actual == direct, (n, r, actual, direct)
    print(f"Total rows={candidate_count}, rows passing prime bounds={passed_count}")
    print("All solutions at or above the reference coefficient (n, r, a, b), a<=b:")
    for solution in solutions:
        print(solution)
    assert solutions == [(REFERENCE_N, REFERENCE_R, 230111, 294839)]
    total = REFERENCE_N + REFERENCE_R
    assert comb(total, 230111) % prod(range(REFERENCE_N + 1, total + 1)) == 0


if __name__ == "__main__":
    main()
