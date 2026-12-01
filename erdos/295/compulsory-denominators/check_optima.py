"""Enumerate the shortest distinct unit-fraction expansions at three cutoffs."""
from fractions import Fraction
from functools import cache


@cache
def largest_mass(start, count):
    return sum((Fraction(1, d) for d in range(start, start + count)), Fraction(0))


def expansions(start, count, mass):
    if largest_mass(start, count) < mass:
        return
    if count == 1:
        if mass.numerator == 1 and mass.denominator >= start:
            yield (mass.denominator,)
        return
    # For the least remaining denominator d, 1/d < mass < count/d.
    first = max(start, mass.denominator // mass.numerator + 1)
    last = (count * mass.denominator - 1) // mass.numerator
    for d in range(first, last + 1):
        if largest_mass(d, count) < mass:
            break
        for rest in expansions(d + 1, count - 1, mass - Fraction(1, d)):
            yield (d,) + rest


def shortest(n):
    length = 1
    while True:
        rows = list(expansions(n, length, Fraction(1)))
        if rows:
            assert len(set(rows)) == len(rows)
            for row in rows:
                assert tuple(sorted(set(row))) == row and row[0] >= n
                assert sum(Fraction(1, d) for d in row) == 1
            return length, rows
        length += 1


if __name__ == "__main__":
    expected = {4: (8, 77), 5: (10, 161), 6: (11, 4)}
    for cutoff, counts in expected.items():
        length, rows = shortest(cutoff)
        common = set.intersection(*(set(row) for row in rows))
        assert (length, len(rows)) == counts
        print(f"Cutoff {cutoff}: minimum {length}, {len(rows)} shortest lists, common {sorted(common)}")
        if cutoff == 6:
            assert 10 in common
            for row in rows:
                print(" ", row)
