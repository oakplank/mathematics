"""Independent support calculation with actual rising factorials at a gate."""

import argparse
from math import factorial, isqrt
from random import Random


def actual_weights(prime, depth, unit):
    """Return the p weights in forward position order. Apply a common unit."""
    modulus = prime**depth
    endpoint = unit * modulus
    start = endpoint - prime
    weights = [1]
    for i in range(1, prime):
        weights.append(weights[-1] * (start + i) % modulus)
    scale = pow(weights[-1], -1, modulus)
    return [(value * scale) % modulus for value in weights]


def distinct_support(prime, levels, seed=404):
    assert prime > 2 and all(prime % d for d in range(2, isqrt(prime) + 1))
    assert levels >= 1
    weights = actual_weights(prime, levels, unit=2)
    order = list(reversed(range(prime)))
    Random(seed).shuffle(order)
    limit = 2 * prime
    width = (limit - 1).bit_length()
    used = 0
    result = []

    def support(start, height, total_depth):
        modulus = prime**total_depth
        if height == 0:
            sums = {0}
            for pos in order[start:start + width]:
                sums.update([(x + weights[pos]) % modulus for x in sums])
                if len(sums) > limit:
                    sums = set(sorted(sums)[:limit])
            return sums
        half = width << (height - 1)
        left = support(start, height - 1, total_depth)
        right = support(start + half, height - 1, total_depth)
        required = prime**height
        buckets = {}
        for value in right:
            buckets.setdefault((-value) % required, []).append(value)
        out = set()
        for value in left:
            for partner in buckets.get(value % required, ()):
                out.add((value + partner) % modulus)
                if len(out) == limit:
                    return out
        return out

    assert 2 * width * (2**levels - 1) <= prime
    for i in range(levels):
        length = width << i
        counts = []
        for _ in range(2):
            values = support(used, i, i + 1)
            assert all(value % (prime**i) == 0 for value in values)
            counts.append(len(values))
            used += length
        assert sum(counts) > prime, (i, counts)
        result.append(tuple(counts))
    return used, result


def complete_directly(prime, depth):
    modulus = prime**depth
    for unit in (1, 2, prime + 1):
        bits = 1
        mask = (1 << modulus) - 1
        for step in actual_weights(prime, depth, unit):
            bits |= ((bits << step) | (bits >> (modulus - step))) & mask
        assert bits == mask


def fixed_seven_witness():
    prime, target = 7, 56
    indices = [1, 6]
    total = sum(factorial(j) for j in indices)
    for start in range(7, 343, 7):
        demand = min(target, sum((start + 7) // (prime**k) for k in range(1, 5)))
        modulus = prime**demand
        values = [factorial(start + j) for j in range(7)]
        table = [(0, 0)]
        for j, value in enumerate(values):
            table += [(residue + value, bits | (1 << j)) for residue, bits in table]
        increment, bits = next(row for row in table if (total + row[0]) % modulus == 0)
        total += increment
        indices.extend(start + j for j in range(7) if bits & (1 << j))
    assert indices == sorted(set(indices)) and indices[0] == 1
    assert sum(factorial(j) for j in indices) % (7**56) == 0
    return indices


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("prime", type=int, default=10007, nargs="?")
    parser.add_argument("levels", type=int, default=8, nargs="?")
    args = parser.parse_args()
    complete_directly(7, 2)
    complete_directly(101, 2)
    witness = fixed_seven_witness()
    print(f"All gate residues attained at (7,2), (101,2), and a "
          f"{len(witness)}-term list starting at 1 passed modulo 7**56.")
    used, counts = distinct_support(args.prime, args.levels)
    print(f"{used} disjoint actual gate positions; distinct divided supports {counts}")
