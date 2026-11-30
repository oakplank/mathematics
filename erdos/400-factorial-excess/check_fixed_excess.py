"""Compare exact factorial splits with the fixed-excess classification."""

from math import factorial, prod


def valuation(number, prime):
    exponent = 0
    while number % prime == 0:
        number //= prime
        exponent += 1
    return exponent


def small_primes(r):
    return [p for p in range(2, r + 1) if all(p % j for j in range(2, p))]


def failure_families(r):
    families = []
    for p in small_primes(r):
        for i in range(1, r + 2):
            exponent = valuation(factorial(i - 1) * factorial(r + 1 - i), p)
            for u in range(1, p**exponent):
                if u % p:
                    families.append((p, i, u))
    return families


def listed_failures(r, limit):
    failures = set()
    for p, i, u in failure_families(r):
        power = p
        while u * power - i <= limit:
            n = u * power - i
            if power > r and n > 0:
                failures.add(n)
            power *= p
    return failures


def local_obstruction(n, r):
    product = prod(range(n + 1, n + r + 2))
    return any(p ** valuation(product, p) > n + r + 1 for p in small_primes(r))


def exact_split(n, r, facts):
    m = n + r
    for a in range(max(1, r), m // 2 + 1):
        b = m - a
        if facts[n] % (facts[a] * facts[b]) == 0:
            return a, b
    return None


def check(r, facts, local_limit):
    exact_limit = len(facts) - r - 1
    predicted = listed_failures(r, local_limit)
    off_list = []
    witnesses = 0
    # A small power can cause a local obstruction before the largest
    # valuation belongs to a unique term. Above this bound the proof applies.
    small_power_bound = prod(p ** (valuation(factorial(r), p)) * r
                             for p in small_primes(r))
    for n in range(1, local_limit + 1):
        obstructed = local_obstruction(n, r)
        if n in predicted:
            assert obstructed, (n, r, "predicted failure passed the local test")
        if n > small_power_bound:
            assert obstructed == (n in predicted), (n, r, "family conversion")
        if n <= exact_limit:
            split = exact_split(n, r, facts)
            if split is None:
                if not obstructed:
                    off_list.append(n)
            else:
                witnesses += 1
                assert not obstructed, (n, r, split)
    print(f"r={r}: {witnesses} direct witnesses up to {exact_limit}; "
          f"largest failure passing the local test there: {max(off_list, default=None)}; "
          f"{len(predicted)} listed inputs through {local_limit}.")


if __name__ == "__main__":
    facts = [factorial(i) for i in range(606)]
    assert exact_split(19, 2, facts) is None and not local_obstruction(19, 2)
    assert failure_families(2) == [(2, 1, 1), (2, 3, 1)]
    for threshold in (2, 3, 5):
        check(threshold, facts, 100_000)
