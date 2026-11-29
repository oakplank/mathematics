"""Check finite words for problem 404. The optional exact scan uses python-flint."""
from math import factorial, isqrt, prod
import sys


def value(indices, x):
    """Evaluate by the original rising products, including the constant 1."""
    return 1 + sum(prod(range(x + 1, x + j + 1)) for j in indices)


def scan(degree):
    from flint import fmpz_poly
    x = fmpz_poly([0, 1])
    anchor = x + 2
    terms = [fmpz_poly([1])]
    for j in range(1, degree + 1):
        terms.append(terms[-1] * (x + j))
    polynomial = terms[0]
    last = 0
    counts = {}
    new = set()
    for index in range(1 << degree):
        mask = index ^ (index >> 1)
        if index:
            bit = last ^ mask
            addend = terms[bit.bit_length()]
            polynomial = polynomial + addend if mask & bit else polynomial - addend
        common = polynomial.gcd(polynomial.derivative())
        multiplicity = 0
        while common.degree() > 0:
            quotient, remainder = divmod(common, anchor)
            if remainder:
                break
            common = quotient
            multiplicity += 1
        key = (multiplicity, str(common))
        if common.degree() > 0 and key not in new:
            print("word with a repeated factor away from -2", mask, common, flush=True)
            new.add(key)
        counts[key] = counts.get(key, 0) + 1
        last = mask
    print("degree at most", degree, "word count by (multiplicity in gcd at -2, remaining gcd)", counts)


def verify():
    for x in range(-90, 91):
        assert value([4], x) == (x*x + 5*x + 5)**2
    for a in (1, 5, 34, 82, 119):
        assert factorial(a) + factorial(a + 4) == factorial(a) * value([4], a)
    assert value([4], 34) == 11**6
    for start in (1, -1):
        y = 256*start
        # Work with the original word divided by its known factors.
        h, remainder = divmod(value([1, 3, 21], y-2), y * 2**16)
        assert remainder == 0 and h % 8 == 0
    anchors = {value([i for i in range(1, 4) if bits >> (i-1) & 1], -4)
               for bits in range(8)}
    assert anchors == {1, -5, 7, -2, -8, 4}
    for p in range(2, 100):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        residues = [0]
        modulus = 1
        for k in range(1, 5):
            new_modulus = modulus * p
            residues = [
                a for old in residues for digit in range(p)
                if value([4], a := old + digit * modulus) % new_modulus**2 == 0
            ]
            assert len(residues) == (2 if p % 5 in (1, 4) else int(p == 5 and k == 1))
            if p == 11 and k == 2:
                assert sorted(residues) == [34, 82]
            modulus = new_modulus
    print("Verified the identity, factorial examples, and four lifts at every prime below 100.")


if __name__ == "__main__":
    verify()
    if len(sys.argv) > 1:
        scan(int(sys.argv[1]))
