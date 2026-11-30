"""Independent checks of the orbit counts and an eleven-element conditioning example."""

from collections import Counter
from itertools import combinations, permutations
from math import comb, factorial, prod
from pathlib import Path


def count_orbits():
    points = frozenset(range(8))
    sides = [frozenset(s) for s in combinations(points, 4) if 0 in s]
    cycle_types = Counter()
    for permutation in permutations(range(8)):
        remaining = set(sides)
        lengths = []
        while remaining:
            side = next(iter(remaining))
            length = 0
            while side in remaining:
                remaining.remove(side)
                length += 1
                side = frozenset(permutation[i] for i in side)
                if 0 not in side:
                    side = points - side
            lengths.append(length)
        cycle_types[tuple(sorted(lengths))] += 1

    fixed = [0] * (len(sides) + 1)
    for lengths, multiplicity in cycle_types.items():
        # A fixed family contains each complete cycle or none of it.
        polynomial = [1] + [0] * len(sides)
        for length in lengths:
            for k in range(len(sides), length - 1, -1):
                polynomial[k] += polynomial[k - length]
        for k, value in enumerate(polynomial):
            fixed[k] += multiplicity * value
    recorded = Path(__file__).with_name('check_eight.out').read_text().splitlines()
    rows = [list(map(int, line.split())) for line in recorded if line[:1].isdigit()]
    if len(rows) != len(fixed):
        raise ValueError('wrong number of orbit counts')
    for k, (size, orbits, labelled, _) in enumerate(rows):
        if size != k or orbits * factorial(8) != fixed[k] or labelled != comb(35, k):
            raise ValueError(f'orbit count disagreement at size {k}')
    print(f'Burnside agrees at all {len(rows)} sizes: {sum(fixed) // factorial(8)} orbits.')


def submasks(mask):
    current = mask
    while current:
        yield current
        current = (current - 1) & mask
    yield 0


def check_conditioning():
    n = 11
    full = (1 << n) - 1
    points = range(n)
    family = set()
    # Choose at most one element from each pair and from the final singleton.
    # Retain all faces up to size four, and an irregular selection at size five.
    for size in range(6):
        for face in combinations(points, size):
            if len({x // 2 for x in face}) == size and (size < 5 or sum(face) % 3 == 1):
                family.add(sum(1 << x for x in face))
    ordinary_failures = 0
    for face in family:
        extensions = 0
        for x in points:
            bit = 1 << x
            if face & bit and (face ^ bit) not in family:
                raise ValueError('downward closure failed')
            if not (face & bit) and (face | bit) in family:
                extensions |= bit
        for other in family:
            gap = other.bit_count() - face.bit_count()
            if gap > 0 and extensions & other == 0:
                if gap >= 2:
                    raise ValueError('additive 2-augmentation failed')
                ordinary_failures += 1
    if ordinary_failures == 0:
        raise ValueError('the control also has ordinary matroid exchange')

    checked = 0
    for free in range(1, full + 1):
        size = free.bit_count()
        if size % 2:
            continue
        middle = size // 2
        for fixed in submasks(full ^ free):
            if fixed not in family:
                continue
            counts = [0] * (size + 1)
            for side in submasks(free):
                if (fixed | side) in family and (fixed | (free ^ side)) in family:
                    counts[side.bit_count()] += 1
            if middle * counts[middle] < (middle + 1) * counts[middle - 1]:
                raise ValueError(f'antipodal inequality failed at {free=}, {fixed=}')
            checked += 1

    for weights in ([1] * n, [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31], list(points)):
        coefficients = [0] * (n + 1)
        for face in family:
            coefficients[face.bit_count()] += prod(weights[x] for x in points if face & (1 << x))
        for k in range(1, n):
            middle = k * (n - k) * coefficients[k]**2
            adjacent = (k + 1) * (n - k + 1) * coefficients[k - 1] * coefficients[k + 1]
            if middle < adjacent:
                raise ValueError(f'weighted coefficient comparison failed at {k=}')
    ranks = [sum(face.bit_count() == k for face in family) for k in range(6)]
    print(f'Eleven-element control: counts {ranks}, {ordinary_failures} ordinary exchange failures, '
          f'{checked} positive-probability even conditionings, three weight choices passed.')


if __name__ == '__main__':
    count_orbits()
    check_conditioning()
