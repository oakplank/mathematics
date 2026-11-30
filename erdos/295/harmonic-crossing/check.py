"""Exact controls for the harmonic-bound note. Python standard library only."""

from fractions import Fraction as F


def canonical_completions(limit):
    sums = [F(0)]
    for n in range(1, 3 * limit + 1):
        sums.append(sums[-1] + F(1, n))
    results = []
    endpoint = 2
    for n in range(2, limit + 1):
        while sums[endpoint] - sums[n - 1] < 1:
            endpoint += 1
        delta = 1 - (sums[endpoint - 1] - sums[n - 1])
        if delta.numerator == 1:
            assert delta.denominator >= endpoint
            results.append((n, endpoint, delta.denominator))
    return results


def e_digit(index):
    if index == 0:
        return 2
    if index % 3 == 2:
        return 2 * ((index + 1) // 3)
    return 1


def cf(digits):
    value = F(digits[-1])
    for digit in reversed(digits[:-1]):
        value = digit + 1 / value
    return value


def check_curvature(j):
    # Consecutive finite forward truncations bracket the true irrational tail.
    r = 3 * j - 2
    prefix = [e_digit(i) for i in range(r + 1)]
    reverse_term = cf([0] + prefix[1:][::-1])
    forward = [e_digit(i) for i in range(r + 1, r + 13)]
    limits = sorted(j * (cf(digits) + reverse_term - (2 * j + 1))
                    for digits in (forward, forward[:-1]))
    assert all(abs(bound - F(1, 4)) < 1 / F(j) for bound in limits)
    return float(sum(limits) / 2)


def test_identity():
    # The three independent coordinates occur in the proof in this order.
    count = 0
    for t in (F(2), F(3, 2), F(47, 43), F(21, 4), F(19, 13)):
        for u in (F(5, 4), F(2), F(71, 60), F(31, 5)):
            for k in (F(1), F(17, 83), F(97, 13)):
                x, y, z = (k * (w - 1 / w) for w in (t, u, t * u))
                a = (z**2 - x**2 - y**2)**2 - 4 * x**2 * y**2
                assert k**2 * a == x**2 * y**2 * z**2
                count += 1
    return count


if __name__ == "__main__":
    examples = canonical_completions(500)
    assert examples[:2] == [(2, 4, 6), (3, 7, 20)]
    print("Cutoffs with a one-term canonical completion through 500:", examples)
    for j in (7, 11, 23, 57, 101, 503):
        print(f"j={j:3d}, j*(1/lambda - 2j - 1) = {check_curvature(j):.9f}")
    print("Exact determinant identities checked:", test_identity())
