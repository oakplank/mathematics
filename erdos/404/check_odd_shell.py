"""Finite controls for the Fourier shell and initial seed in the measure proof."""

from collections import Counter
from itertools import product
from math import factorial


def eval_pair(x, digits):
    value, derivative = digits[0], 0
    term, slope = 1, 0
    for j, digit in enumerate(digits[1:], 1):
        slope = slope * (x+j) + term
        term *= x+j
        value += digit * term
        derivative += digit * slope
    return value, derivative


def local_lifts():
    # On a source ball of depth h+1, compare two consecutive target depths.
    # The bad control includes the double zero at -2 of 1+pi_1+pi_2.
    regular = singular_failures = proper_slopes = 0
    for p in (3, 5):
        h, d = 2, 5
        modulus = p**d
        ball_modulus = p**(h+1)
        for tail in product((-1, 0, 1), repeat=3):
            word = (1,) + tail
            coarse = Counter()
            fine = Counter()
            for y in range(modulus):
                value, _ = eval_pair(y, word)
                if value % (modulus//p) == 0:
                    coarse[y % ball_modulus] += 1
                    if value % modulus == 0:
                        fine[y % ball_modulus] += 1
            for ball, count in coarse.items():
                _, slope = eval_pair(ball, word)
                if slope % (p**h):
                    assert p * fine[ball] == count
                    regular += 1
                    proper_slopes += slope % p == 0
                elif word == (1, 1, 1, 0) and p*fine[ball] != count:
                    singular_failures += 1
    assert regular and proper_slopes and singular_failures
    print(f"{regular} nonempty regular balls lifted exactly; "
          f"{proper_slopes} had nonunit slope. The double-root control failed as expected.")


def shell(coefficients, p, k):
    modulus = p**k
    counts = Counter({0: 1})
    for a in coefficients:
        extended = counts.copy()
        for r, count in counts.items():
            extended[(r+a) % modulus] += count
        counts = extended
    coarse = Counter()
    for r, count in counts.items():
        coarse[r % (modulus//p)] += count
    numerator = modulus * sum(i*i for i in counts.values())
    numerator -= (modulus//p) * sum(i*i for i in coarse.values())
    return numerator, 4**len(coefficients)


def compare_masks():
    comparisons = strict = 0
    for p in (3, 5):
        for x in range(0, 3*p*p, p):
            coefficients = [1]
            for j in range(1, 2*p):
                coefficients.append(coefficients[-1] * (x+j))
            mask = (0, 1, 3, 4, 5) if p == 3 else (0, 1, 2, 5, 6, 7)
            for k in range(1, 6):
                a, b = shell(coefficients, p, k)
                c, d = shell([coefficients[i] for i in mask], p, k)
                assert 0 <= a*d <= b*c
                strict += a*d < b*c
                comparisons += 1
    assert strict
    for p in (3, 5, 7, 11, 19, 101):
        word = (1,) + (0,) * (p-2) + (1, 1)
        value, slope = eval_pair(0, word)
        assert value % p == 0 and slope % p == factorial(p-1) % p == p-1
    print(f"{comparisons} full and masked shell comparisons passed, "
          f"{strict} strict. Six unit-slope seeds passed.")


if __name__ == "__main__":
    local_lifts()
    compare_masks()
