"""Finite arithmetic checks for the odd-prime window criterion."""

from collections import Counter
from itertools import product
from math import factorial, isqrt


def valuation(number, prime):
    assert number
    order = 0
    while number % prime == 0:
        number //= prime
        order += 1
    return order


def rising(start, degree):
    value = 1
    for offset in range(1, degree + 1):
        value *= start + offset
    return value


def gate_peak(start, prime, width):
    modulus = prime ** valuation(start + prime, prime)
    weights = [rising(start, i) for i in range(width)]
    counts = Counter(
        sum(sign * weight for sign, weight in zip(signs, weights)) % modulus
        for signs in product((-1, 0, 1), repeat=width)
    )
    return max(counts.values())


def check_gates():
    count = 0
    for quotient in range(-117, 118):
        for phase in range(2):
            gates = [3 * (quotient + step) for step in range(6)]
            if -3 in gates:
                continue
            actual = 1
            for step, start in enumerate(gates):
                width = 3 if (phase + step) % 2 == 0 else 2
                actual *= gate_peak(start, 3, width)
            assert actual <= 3**3 * 9**2 * 5 < 3**9
            count += 1
        if quotient != -1:
            assert gate_peak(5 * quotient, 5, 3) <= 6
            count += 1
    assert 2**5 > 3**3
    assert 6**4 < 5**5 < 2**12
    return count


def check_anchors():
    count = 0
    for prime in (3, 5):
        for s in range(3, prime + 3):
            weights = [rising(-s, i) for i in range(1, s)]
            bound = 1 + sum(factorial(s - 1) // factorial(s - i - 1)
                            for i in range(1, s))
            for signs in product((-1, 0, 1), repeat=s - 1):
                value = 1 + sum(sign * weight for sign, weight in zip(signs, weights))
                assert value % (s - 1) == 1
                assert 0 < abs(value) <= bound
                count += 1
    return count


def prime_numbers(bound):
    flags = bytearray(b"\1") * bound
    flags[0:2] = b"\0\0"
    for prime in range(2, isqrt(bound - 1) + 1):
        if flags[prime]:
            start = prime * prime
            flags[start::prime] = bytes((bound - 1 - start) // prime + 1)
    return [prime for prime, flag in enumerate(flags) if flag]


def enough_bits(prime):
    """Smallest integer m with 2**(m*(p-1)) > p**p, for odd p."""
    upper = prime.bit_length()
    gap = 2**upper - prime
    if gap >= 2 * upper:
        # (p-1) log(2**upper / p) >= gap/2 > log(p).
        return upper
    return upper if (1 << (upper * (prime - 1))) > prime**prime else upper + 1


def two_run_certificate(prime, bits):
    first = bits // 2
    second = bits - first
    starts1 = prime - first + 1
    starts2 = prime - first - 2 * second + 2
    if starts2 <= 0:
        return False

    def energy_numerator(length, starts):
        words = 3**length
        return starts * words + (length - 1) * words * (words - 1)

    return (energy_numerator(first, starts1) * energy_numerator(second, starts2)
            < prime**2 * starts1 * starts2)


def mask_peak(prime, positions):
    counts = [1] + [0] * (prime - 1)
    selected = set(positions)
    unit = 1
    for position in range(max(selected) + 1):
        if position:
            unit = unit * position % prime
        if position in selected:
            counts = [count + counts[(i - unit) % prime] + counts[(i + unit) % prime]
                      for i, count in enumerate(counts)]
    return max(counts)


def check_remaining_primes(bound=65536):
    overrides = {
        7: [(0, 2, 4), (0, 1, 2, 4)],
        13: [(0, 1, 3, 7), (0, 1, 5, 6, 7)],
        29: [(0, 1, 2, 3, 8, 9)],
        31: [(2, 3, 4, 7, 9, 12)],
    }
    energies = []
    masks = []
    for prime in prime_numbers(bound):
        if prime < 7:
            continue
        bits = enough_bits(prime)
        if two_run_certificate(prime, bits):
            energies.append(prime)
            continue
        designs = overrides.get(prime, [range(bits)])
        period = len(designs)
        total_bits = sum(map(len, designs))
        peaks = [mask_peak(prime, design) for design in designs]
        peak_product = 1
        for peak in peaks:
            peak_product *= peak
        assert (1 << (total_bits * (prime - 1))) > prime**(prime * period), prime
        assert peak_product**(prime - 1) < prime**(prime * period), prime
        masks.append(prime)
    return energies, masks


if __name__ == "__main__":
    print(f"{check_gates()} aligned gate counts passed")
    print(f"{check_anchors()} signed anchor evaluations passed")
    energy_primes, mask_primes = check_remaining_primes()
    print(f"{len(energy_primes)} primes passed the two-run bound; "
          f"{len(mask_primes)} passed direct masks, largest {max(mask_primes)}")
