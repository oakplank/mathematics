"""Independent singleton-mask check, using direct counts and five endpoint inequalities."""

from fractions import Fraction
from math import comb, factorial, isqrt, prod


def primes_below(bound):
    sieve = bytearray(b"\x01") * bound
    sieve[:2] = b"\x00\x00"
    for q in range(2, isqrt(bound - 1) + 1):
        if sieve[q]:
            sieve[q*q::q] = bytes((bound - 1 - q*q) // q + 1)
    return [q for q in range(2, bound) if sieve[q]]


def entropy_width(p):
    m = p.bit_length()
    gap = (1 << m) - p
    # The second binomial term alone can certify (1+gap/p)^(p-1)>p.
    if comb(p-1, 2) * gap**2 > p**3 or (1 << (m*(p-1))) > p**p:
        return m
    m += 1
    assert (1 << (m*(p-1))) > p**p
    return m


def fibre_maximum(weights, p):
    counts = [1] + [0] * (p-1)
    for w in weights:
        counts = [counts[i] + counts[(i-w) % p] + counts[(i+w) % p]
                  for i in range(p)]
    return max(counts)


def run():
    overrides = {
        7: ((0, 2, 4), (0, 1, 2, 4)),
        13: ((0, 1, 3, 7), (0, 1, 5, 6, 7)),
        29: ((0, 1, 2, 3, 8, 9),),
    }
    direct = 0
    for p in primes_below(4096):
        if p < 7:
            continue  # The separate three- and five-adic gates are checked in the primary verifier.
        m = entropy_width(p)
        designs = overrides.get(p, (range(m),))
        peaks = [fibre_maximum([factorial(j) % p for j in design], p) for design in designs]
        target = p**(p*len(designs))
        assert prod(peaks)**(p-1) < target < 2**((p-1)*sum(map(len, designs))), p
        direct += 1

    # For 4096 <= p < 65536, p^(1/(p-1)) < 21/20 (decreasing in p).
    # Hence 13 <= m <= 17 and p >= floor(2^(m-1) * 20/21).
    assert 21**4095 > 4096 * 20**4095
    def energy(bits, starts):
        words = 3**bits
        return words + Fraction((bits-1)*words*(words-1), starts)
    for m in range(13, 18):
        lower = 2**(m-1)*20//21
        short, long = m//2, (m+1)//2
        # For fixed m both energies decrease as p increases.
        assert energy(short, lower-short+1)*energy(long, lower-short-2*long+2) < lower**2
    print(f"{direct} primes passed explicit mask counts; five rational inequalities cover "
          "all primes from 4096 through 65535.")


if __name__ == "__main__":
    run()
