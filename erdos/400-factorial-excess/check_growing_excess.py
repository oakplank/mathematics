"""Independent finite comparisons for the two growing-excess theorems."""

from math import factorial, lcm, prod

from check_fixed_excess import failure_families, small_primes, valuation


def cofactor_sets(x, r):
    predictions = {p: set() for p in small_primes(r)}
    for p, shift, unit in failure_families(r):
        multiple = unit
        while multiple <= 2 * x + shift:
            n = multiple - shift
            if x < n:
                predictions[p].add(n)
            multiple *= p
    return predictions


def check_interval(x, r):
    assert x > r * 2**r
    predicted = cofactor_sets(x, r)
    measured = {p: set() for p in predicted}
    for n in range(x + 1, 2 * x + 1):
        product = prod(range(n + 1, n + r + 2))
        for p in predicted:
            if p ** valuation(product, p) > n + r + 1:
                measured[p].add(n)
    assert measured == predicted
    binary_main = sum(
        2 ** (r - 1 - j.bit_count() - (r - j).bit_count())
        for j in range(r + 1)
    )
    binary = len(measured[2])
    assert abs(binary - binary_main) <= (r + 1) * (r + 2)
    total = len(set().union(*measured.values()))
    print(f"({x}, {2*x}], r={r}: binary {binary}, "
          f"binary main term {binary_main}, any prime {total}")


def check_common_pairs():
    # Direct factorial division checks the sieve independently of Kummer's formula.
    facts = [factorial(n) for n in range(530)]
    possible_primes = small_primes(529)
    local_only_failures = 0
    guaranteed_pairs = 0
    for n in range(12, 513):
        for r in (2, 3, 4, 5):
            m = n + r
            w = prod(range(n + 1, m + 1))
            primes = small_primes(2 * r)
            q = prod(
                p ** valuation(w * (m + 1), p) if p <= r else p
                for p in primes
            )
            row_lcm = lcm(*range(1, m + 2)) // (m + 1)
            actual = any(facts[n] % (facts[a] * facts[m-a]) == 0
                         for a in range(1, m // 2 + 1))
            if row_lcm % w:
                assert not actual
            elif not actual:
                local_only_failures += 1
            large_divisors = [p for p in possible_primes if 2*r < p <= m and w % p == 0]
            for a in range(q - 1, m, q):
                if a < 1 or any(a % p < r for p in large_divisors):
                    continue
                assert actual and facts[n] % (facts[a] * facts[m-a]) == 0
                guaranteed_pairs += 1
    assert local_only_failures and guaranteed_pairs
    print(f"2004 exact rows: {local_only_failures} fail only jointly, "
          f"{guaranteed_pairs} pairs certified by progression")


if __name__ == "__main__":
    check_common_pairs()
    for case in ((4096, 6), (17011, 9), (66013, 12)):
        check_interval(*case)
