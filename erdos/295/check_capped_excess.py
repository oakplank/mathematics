"""Exact finite checks of the coprime split and the removal of repetitions."""

from collections import Counter
from fractions import Fraction
from math import prod


def sum_units(denominators):
    return sum((Fraction(1, n) for n in denominators), Fraction())


def binary_units(numerator, denominator):
    """Split a numerator into bits. Each selected bit must divide denominator."""
    terms = []
    while numerator:
        bit = numerator & -numerator
        assert denominator % bit == 0
        terms.append(denominator // bit)
        numerator -= bit
    return terms


def packet_units(numerator, denominator):
    """Use a binary expansion in place of the asymptotic short-fraction lemma."""
    power = 1 << denominator.bit_length()
    quotient, remainder = divmod(numerator * power, denominator)
    return binary_units(quotient, power) + binary_units(remainder, denominator * power)


def pack(denominator, largest_prime_power, group_limit):
    powers = []
    for p in range(2, largest_prime_power + 1):
        if denominator % p:
            continue
        power = 1
        while denominator % p == 0:
            power *= p
            denominator //= p
        assert power <= group_limit
        powers.append(power)
    assert denominator == 1
    groups = []
    current = 1
    for power in powers:
        if current * power > group_limit:
            groups.append(current)
            current = 1
        current *= power
    if current > 1:
        groups.append(current)
    return groups


def carry(denominators):
    counts = Counter(denominators)
    # Process the largest pending value first. New terms are always smaller.
    pending = {n for n, count in counts.items() if count > 1}
    while pending:
        n = max(pending)
        pending.remove(n)
        pairs, counts[n] = divmod(counts[n], 2)
        assert n % 2 == 0, "two copies at an odd denominator"
        counts[n // 2] += pairs
        if counts[n // 2] > 1:
            pending.add(n // 2)
    return sorted(n for n, count in counts.items() if count)


def assemble(value, groups):
    assert 1 < value < 2 and prod(groups) == value.denominator
    # Each binary expansion uses at most twice the bit length of its modulus.
    term_bound = sum(2 * b.bit_length() for b in groups)
    scale = 1 << (max(2, len(groups), term_bound) - 1).bit_length()
    packet_terms = []
    correction = scale * value
    for b in groups:
        inverse = pow(value.denominator // b, -1, b)
        residue = (scale * value.numerator * inverse) % b
        correction -= Fraction(residue, b)
        packet_terms.extend(scale * d for d in packet_units(residue, b))
    assert len(packet_terms) <= term_bound
    assert correction.denominator == 1 and 0 < correction < 2 * scale
    before = binary_units(int(correction), scale) + packet_terms
    after = carry(before)
    assert sum_units(after) == value and len(after) == len(set(after))
    assert max(after) <= max(before) and len(after) <= len(before)
    assert max(after) <= 2 * scale * max(groups) ** 2
    return after, len(before) - len(after)


def check_cutoff(start, packet_size):
    remainder = Fraction(1)
    m = start
    while remainder > Fraction(1, m):
        remainder -= Fraction(1, m)
        m += 1
    p = m - 1
    value = 1 + p * remainder
    groups = pack(value.denominator, p, max(p, packet_size))
    tail, carries = assemble(value, groups)
    answer = list(range(start, p)) + [p * d for d in tail]
    assert min(answer) >= start and sum_units(answer) == 1
    assert answer == sorted(set(answer))
    return answer, len(groups), carries


if __name__ == "__main__":
    assert carry([4, 4, 2, 12, 12, 6]) == [1, 3]
    # Dropping the class-mass bound really can break the carry.
    try:
        carry([3, 3])
    except AssertionError:
        pass
    else:
        raise AssertionError("illegal odd carry went undetected")

    checks = 0
    carries = 0
    for start in [*range(2, 101), 137, 251, 509]:
        for packet_size in (8, 256, 4096):
            answer, groups, saved = check_cutoff(start, packet_size)
            checks += 1
            carries += saved
            if start in (4, 137, 509) and packet_size == 256:
                print(f"N={start}, groups={groups}, terms={len(answer)}, "
                      f"maximum={max(answer)}, carries={saved}")
    print(f"{checks} exact constructions passed, {carries} carries.")
