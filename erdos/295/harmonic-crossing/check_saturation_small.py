"""Exhaust the lower range of the first-harmonic-crossing certificate."""

from bisect import bisect_right
from math import gcd, isqrt, lcm


def primes_to(end):
    sieve = bytearray([1]) * (end + 1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(end) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((end - p*p) // p + 1)
    return [p for p in range(2, end + 1) if sieve[p]]


def find_witness(n, m, ceiling):
    base = lcm(*range(n, ceiling + 1))
    weights = [0] * (ceiling + 1)
    prefix = [0] * (ceiling + 1)
    suffix_gcd = [0] * (ceiling + 2)
    for i in range(n, ceiling + 1):
        weights[i] = base // i
        prefix[i] = prefix[i - 1] + weights[i]
    for i in range(ceiling, n - 1, -1):
        suffix_gcd[i] = gcd(suffix_gcd[i + 1], weights[i])
    calls = 0

    def visit(low, count, target):
        nonlocal calls
        calls += 1
        if target <= 0 or target % suffix_gcd[low]:
            return None
        if count == 1:
            y, rem = divmod(base, target)
            return [y] if rem == 0 and low <= y <= ceiling else None
        for i in range(low, ceiling - count + 2):
            if prefix[i + count - 1] - prefix[i - 1] < target:
                break
            tail = visit(i + 1, count - 1, target - weights[i])
            if tail is not None:
                return [i] + tail
        return None

    witness = visit(n, m - n + 1, base)
    if witness:
        assert sorted(set(witness)) == witness and len(witness) == m - n + 1
        assert sum(base // d for d in witness) == base
    return witness, calls


def check(end):
    primes = primes_to(3 * end + 1)
    scale = 1 << 160
    lo = 0
    m = 1
    support = loss = 0
    survivors = []
    for n in range(2, end + 1):
        while lo + m - n + 1 < scale:
            m += 1
            lo += scale // m
        # Check the moving exact crossing lies between the rounded enclosures.
        assert m <= 3 * end + 1 and lo >= scale
        deficit_low = scale - (lo - scale // m + m - n)
        assert deficit_low > 0
        ceiling = scale // deficit_low

        first = bisect_right(primes, m // 2)
        last = bisect_right(primes, m)
        excess_high = lo + m - n + 1 - scale
        edits = (1 + isqrt(1 + 8 * m * m * excess_high // scale)) // 2
        forced = last - first - 2 * edits
        if m >= 16 and forced > 0 and (m // 2) ** min(forced, 12) > ceiling:
            support += 1
        elif m >= 16 and ceiling < (m // 2) ** 4:
            weight = sum(min(scale // p - (scale // m + 1),
                             scale // m - (scale // (2 * p) + 1),
                             scale // (4 * m)) for p in primes[first:last])
            if weight > excess_high:
                loss += 1
            else:
                survivors.append((n, m, ceiling))
        else:
            survivors.append((n, m, ceiling))
        lo -= scale // n
    print(f'{support} exclusions by prime support, {loss} by weighted loss, '
          f'{len(survivors)} exact searches')
    found = []
    for n, m, ceiling in survivors:
        witness, calls = find_witness(n, m, ceiling)
        print(f'N={n}, endpoint={m}, ceiling={ceiling}, nodes={calls}, witness={witness}')
        if witness:
            found.append(n)
    assert found == [2, 3]


if __name__ == '__main__':
    check(1_000_000)
