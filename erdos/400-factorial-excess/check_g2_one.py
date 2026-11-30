"""Check the excess-one classification and the sufficient witness construction."""

from math import comb, factorial, gcd


def power_of_two(number):
    return number > 0 and number & (number - 1) == 0


def in_proved_family(m):
    return power_of_two(m - 1) or power_of_two(m + 1)


def odd_part(number):
    return number // (number & -number)


def sufficient_witness(m):
    odd_m = odd_part(m)
    odd_previous = odd_part(m - 1)
    if m % 2 == 0:
        choices = range(3, m - 1, 2)
        bit_mask = 0
    elif m % 4 == 1:
        choices = range(2, m - 1, 4)
        bit_mask = (m - 1) & -(m - 1)
    else:
        choices = range(2, m - 1)
        bit_mask = (m + 1) & -(m + 1)

    for a in choices:
        if bit_mask and not (a & bit_mask):
            continue
        if gcd(a, odd_m) == 1 and gcd(a * (a - 1), odd_previous) == 1:
            return a
    return None


def exact_witness(m):
    return next(
        (a for a in range(2, m // 2 + 1) if comb(m, a) % (m * (m - 1)) == 0),
        None,
    )


def direct_excess(n):
    factorials = [factorial(a) for a in range(n + 1)]
    return max(
        a + b - n
        for a in range(1, n + 1)
        for b in range(1, n + 1)
        if factorials[n] % (factorials[a] * factorials[b]) == 0
    )


def main():
    exceptions = []
    rescued = []
    for n in range(1, 7998):
        m = n + 2
        if in_proved_family(m):
            # For these sparse inputs, exact divisions check the proof's
            # obstruction. An adjacent-binomial recurrence keeps this cheap.
            coefficient = 1
            for a in range(1, m // 2 + 1):
                coefficient = coefficient * (m - a + 1) // a
                assert coefficient % (m * (m - 1)), (n, a)
            continue
        a = sufficient_witness(m)
        if a is None:
            a = exact_witness(m)
            if a is None:
                exceptions.append(n)
                continue
            rescued.append((n, a, m - a))
        assert comb(m, a) % (m * (m - 1)) == 0, (n, a)

    assert exceptions == [2, 4, 8, 14, 19], exceptions
    assert rescued == [(11, 6, 7)], rescued
    for n in range(1, 81):
        predicted = in_proved_family(n + 2) or n in exceptions
        assert (direct_excess(n) == 1) == predicted, n
    print("Checked all n from 1 through 7997 by exact divisibility.")
    print("Excess-one cutoffs outside the two families:", exceptions)
    print("Exact witnesses missed by the sufficient test (n, a, b):", rescued)
    print("Direct factorial maxima agree through n=80; g_2(63) =", direct_excess(63))


if __name__ == "__main__":
    main()
