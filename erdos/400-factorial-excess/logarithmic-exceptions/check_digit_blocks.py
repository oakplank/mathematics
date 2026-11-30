"""Exact controls for the digit-block and frequency reductions in Section 1."""

from collections import Counter
from fractions import Fraction


def digits(value, prime, width):
    result = []
    for _ in range(width):
        value, digit = divmod(value, prime)
        result.append(digit)
    return result


def check_blocks(prime, multiplier, count, start, shift, endpoint, width):
    modulus = prime**endpoint
    bins = prime**width
    actual = Counter()
    via_intervals = Counter()
    for index in range(start, start + count):
        value = multiplier * index + shift
        assert value >= 0
        word = digits(value, prime, endpoint)[endpoint - width :]
        label = sum(digit * prime**i for i, digit in enumerate(word))
        actual[label] += 1
        via_intervals[(value % modulus) * bins // modulus] += 1
    assert actual == via_intervals
    variation = Fraction(sum(abs(bins * actual[j] - count) for j in range(bins)), 2 * count * bins)
    return variation


def check_frequencies(prime, multiplier, endpoint, limit):
    modulus = prime**endpoint
    for frequency in range(1, limit + 1):
        reduced, reduced_modulus = frequency, modulus
        while reduced % prime == 0 and reduced_modulus > 1:
            reduced //= prime
            reduced_modulus //= prime
        phase = Fraction((frequency * multiplier) % modulus, modulus)
        reduced_phase = Fraction((reduced * multiplier) % reduced_modulus, reduced_modulus)
        assert phase == reduced_phase
        distance = min(phase, 1 - phase)
        nearest = (2 * reduced * multiplier + reduced_modulus) // (2 * reduced_modulus)
        x, y = reduced * multiplier, nearest * reduced_modulus
        assert abs(x - y) == distance * reduced_modulus


def main():
    rows = [
        (2, 3**4 * 5**2, 2587, 631, -17, 10, 4),
        (3, 2**9 * 5, 2813, 143, 928, 7, 3),
        (5, 2**6 * 3**2, 3131, 75, -201, 5, 3),
        (7, 5**4 * 3, 4159, 1211, -3379, 4, 2),
    ]
    total = 0
    for prime, multiplier, count, start, shift, endpoint, width in rows:
        variation = check_blocks(prime, multiplier, count, start, shift, endpoint, width)
        check_frequencies(prime, multiplier, endpoint, prime**2 + 3)
        assert 0 < variation < Fraction(1, 5)
        total += count
    # Each full period of a progression with unit step modulo p^m is exactly uniform.
    for prime in (2, 3, 5, 7):
        assert check_blocks(prime, prime + 1, prime**4, 19, -23, 4, 2) == 0
    # Here the step forces the last two ternary digits to zero.
    assert check_blocks(3, 3**2, 3**5, 1, 0, 2, 2) == Fraction(8, 9)
    # Here the leading digit is zero throughout, outside the central window.
    assert check_blocks(2, 1, 600, 1, 0, 12, 1) == Fraction(1, 2)
    print(f"Four shifted progressions, {total} digit blocks, four full periods, two negative controls.")


if __name__ == "__main__":
    main()
