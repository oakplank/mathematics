"""Check a single-gate certificate with disjoint factorial positions."""

import argparse
from math import isqrt
from random import Random


def gate_digits(prime, levels, seed=404):
    if prime < 3 or any(prime % d == 0 for d in range(2, isqrt(prime) + 1)):
        raise ValueError('an odd prime is required')
    if levels < 1:
        raise ValueError('the depth must be positive')

    cap = 2 * prime
    width = (cap - 1).bit_length()
    positions_needed = 2 * width * (2**levels - 1)
    if positions_needed > prime:
        raise ValueError(f'{positions_needed} disjoint positions needed, {prime} available')

    modulus = prime**levels
    # Unit weights (-1)^i/i!, 0 <= i < p, in the reversed gate.
    weights = [1]
    for i in range(1, prime):
        weights.append(-weights[-1] * pow(i, -1, modulus) % modulus)
    Random(seed).shuffle(weights)
    positions = iter(weights)

    def menu(depth, top):
        # Each output is a realizable subset sum divided by p**depth,
        # reduced modulo p**(top-depth), using its own positions only.
        if depth == 0:
            mod = prime**top
            residues = [0]
            for _ in range(width):
                weight = next(positions)
                residues += [(old + weight) % mod for old in residues]
            return residues[:cap]

        left = menu(depth - 1, top)
        right = menu(depth - 1, top)
        buckets = {}
        for value in right:
            buckets.setdefault(value % prime, []).append(value)
        result = []
        mod = prime**(top - depth)
        for value in left:
            for other in buckets.get(-value % prime, ()):
                result.append(((value + other) // prime) % mod)
                if len(result) == cap:
                    return result
        return result

    counts = []
    for d in range(levels):
        left = set(menu(d, d + 1))
        right = set(menu(d, d + 1))
        if len(left) + len(right) <= prime:
            raise ArithmeticError(f'digit {d} failed with {len(left)} and {len(right)}')
        counts.append((len(left), len(right)))
    return positions_needed, counts


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('prime', type=int)
    parser.add_argument('levels', type=int)
    parser.add_argument('--seed', type=int, default=404)
    args = parser.parse_args()
    used, counts = gate_digits(args.prime, args.levels, args.seed)
    print(f'{args.prime}: {used} disjoint positions, {counts}')
    print('fixed-start exponent at least', sum(args.prime**j for j in range(1, args.levels + 1)))
