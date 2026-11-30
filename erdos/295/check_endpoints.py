"""Exact finite checks of the endpoint prime assertion in exceptional-starts.md."""
from fractions import Fraction
from math import comb, isqrt, prod


def prime_divisors(n):
    p = 2
    while p <= isqrt(n):
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        yield n


def check(start, distance, upper, upper_distance):
    lower = range(start, start + distance)
    higher = range(upper + 1, upper + upper_distance + 1)
    primes = {p for x in lower for p in prime_divisors(x) if p > 4 * distance}
    assert upper_distance < 4 * distance and all(p*p > higher[-1] for p in primes)
    difference = sum((Fraction(1, i) for i in lower), Fraction(0)) - sum(
        (Fraction(1, i) for i in higher), Fraction(0)
    )
    product = prod(primes)
    binomial = comb(start + distance - 1, distance)
    assert binomial % product == 0 and difference.denominator % product == 0
    shared = [p for p in primes if any(y % p == 0 for y in higher)]
    return len(primes), len(shared)


if __name__ == "__main__":
    trials = all_primes = shared_primes = 0
    for start in (80, 132, 359, 1000, 2003, 4397, 10009, 17789):
        for distance in (isqrt(start), isqrt(start) + 7, 2 * isqrt(start)):
            for shift in (-2, 0, 2):
                primes, shared = check(start, distance, 2718 * start // 1000,
                                       2718 * distance // 1000 + shift)
                trials += 1
                all_primes += primes
                shared_primes += shared
    assert shared_primes and all_primes > shared_primes
    # With y-x divisible by p^2 the two contributions really can cancel.
    assert (Fraction(1, 5) - Fraction(1, 30)).denominator % 5 != 0
    print(f"{trials} interval checks, {all_primes} prime tests, "
          f"{shared_primes} with multiples in both endpoint intervals")
