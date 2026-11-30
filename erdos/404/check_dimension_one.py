"""Exact finite controls for the signed-window count in dimension-one.md."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod


def valuation(value):
    return (value & -value).bit_length() - 1 if value else float("inf")


def rising(x, n):
    return prod(range(x + 1, x + n + 1))


def signed_fibres():
    cases = 0
    for x in range(0, 32, 2):
        weights = [rising(x, i) for i in range(15)]
        for first in (0, 2, 4):
            for stop in range(first + 2, min(first + 8, 14) + 1, 2):
                modulus = 1 << valuation(weights[stop])
                counts = Counter(
                    sum(d * z for d, z in zip(bits, weights[first:stop])) % modulus
                    for bits in product((-1, 0, 1), repeat=stop-first)
                )
                pair_bound = prod(5 if valuation(x+i+2) == 1 else 3
                                  for i in range(first, stop, 2))
                assert max(counts.values()) <= pair_bound
                cases += 1
    # Both one-pair bounds can actually occur.
    assert max(Counter((a-b) % 2 for a,b in product((-1,0,1),repeat=2)).values()) == 5
    assert max(Counter((a-b) % 4 for a,b in product((-1,0,1),repeat=2)).values()) == 3
    return cases


def mismatch_controls():
    cases = 0
    p = 6
    words = list(product((0,1), repeat=p))
    for x in range(0, 14, 2):
        coeffs = [rising(x,i) for i in range(p)]
        modulus = 1 << valuation(rising(x,p))
        sums = [sum(z*d for z,d in zip(coeffs,word)) for word in words]
        for ai, word in enumerate(words):
            for bi in range(ai):
                other = words[bi]
                j = next(i for i in range(p) if word[i] != other[i])
                sign = word[j] - other[j]
                signed = 1 + sum(
                    sign*(word[i]-other[i])*rising(x+j,i-j) for i in range(j+1,p)
                )
                difference = sums[ai]-sums[bi]
                assert difference == sign*coeffs[j]*signed
                assert (difference % modulus == 0) == (
                    valuation(signed) >= valuation(rising(x,p))-valuation(coeffs[j])
                )
                cases += 1
    return cases


def constants_and_root():
    r = Fraction(2,3)**16
    assert 15**16 < 2**63
    assert 2*r-(1-r)/64+Fraction(48,2**20) < -Fraction(1,100)
    for digits in product((-1,0,1),repeat=3):
        value = 1-3*digits[0]+6*digits[1]-6*digits[2]
        assert value % 3 == 1 and valuation(value) <= 4
    def q(x):
        return x+2+prod(x+i for i in (1,3,4,5,6))
    assert q(0) == 362 and q(-2) == -24
    modulus = 1 << 12
    roots = [a for a in range(0,modulus,2) if q(a) % modulus == 0]
    assert len(roots) == 1 and roots[0] != (-2)%modulus
    assert (1+rising(roots[0],1)+rising(roots[0],2)+rising(roots[0],6))%modulus == 0


if __name__ == "__main__":
    constants_and_root()
    print(f"{signed_fibres()} exact signed-window maxima respected their bounds")
    print(f"{mismatch_controls()} first-disagreement factorizations agreed")
    print("Both rational constant bounds, all signed anchors and the Hensel example passed")
