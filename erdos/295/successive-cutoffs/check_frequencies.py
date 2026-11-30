"""Independent exact controls. Run with py -3 -B finite_checks.py."""

from collections import Counter
from fractions import Fraction as F
from itertools import count
import json
from math import lcm
from pathlib import Path


def mass(ds):
    return sum((F(1, d) for d in ds), F(0))


def lists(target, start, size):
    """All strictly increasing lists with this sum, no denominator ceiling."""
    if size == 1:
        if target.numerator == 1 and target.denominator >= start:
            yield (target.denominator,)
        return
    # With further positive terms, 1/d < target < size/d.
    low = max(start, target.denominator // target.numerator + 1)
    high = (size * target.denominator - 1) // target.numerator
    for d in range(low, high + 1):
        if mass(range(d, d + size)) < target:
            break
        for tail in lists(target - F(1, d), d + 1, size - 1):
            yield (d, *tail)


def verify_unit_list(ds, cutoff):
    assert len(set(ds)) == len(ds) and min(ds) >= cutoff
    common = lcm(*ds)
    assert sum(common // d for d in ds) == common


def all_repairs(ds, n):
    assert n in ds
    keep = set(ds) - {n}
    triples = set(lists(F(1, n), n + 1, 3))
    free = sorted(t for t in triples if keep.isdisjoint(t))
    outputs = set()
    for triple in free:
        result = tuple(sorted(keep.union(triple)))
        verify_unit_list(result, n + 1)
        assert len(result) == len(ds) + 2
        outputs.add(result)
    assert len(outputs) == len(free)
    return len(triples), free


def small_optima():
    for n in (2, 3, 4, 5, 6):
        for size in count(1):
            first = next(lists(F(1), n, size), None)
            if first is not None:
                break
        verify_unit_list(first, n)
        print(f'k({n})={size}, first optimum {first}')
        if n in (2, 3):
            all_lists = list(lists(F(1), n, size))
            rows = [all_repairs(ds, n) for ds in all_lists]
            print(f'  {len(all_lists)} optima, {rows[0][0]} triples of 1/{n}, '
                  f'free triple counts {dict(Counter(len(free) for _, free in rows))}')
            if n == 3:
                assert size == 5 and all(not free for _, free in rows)
        if n == 4:
            assert size == 8
            # When the true step is two, every free triple gives a shortest successor.
            ds = (4, 5, 6, 8, 9, 11, 18, 1320)
            verify_unit_list(ds, 4)
            _, free = all_repairs(ds, 4)
            assert len(free) == 4
            print(f'  four shortest outputs at 5 from {ds}, added triples {free}')
        if n == 6:
            # The only unrestricted distinct pair with sum 1/5 is (6,30).
            assert set(lists(F(1, 5), 6, 2)) == {(6, 30)}
            optima = list(lists(F(1), n, size))
            winners = [ds for ds in optima if {6, 30} <= set(ds)]
            assert len(optima) == 4 and not winners
            print(f'  {len(winners)}/{len(optima)} optima contain the reverse pair (6,30)')


def published_cutoff():
    records = json.loads((Path(__file__).resolve().parent /
                          'bae-certificates.json').read_text(encoding='utf-8'))
    bae = next(tuple(map(int, row['denominators'])) for row in records['records']
               if row['minimum'] == 18)
    # Nhan's 19 November submission. The sources in the paper identify the input.
    nhan = (*range(18, 37), 38, 39, 40, 42, 44, 45, 46, 48, 52, 55, 62, 72,
            108, 65569, 107805600)
    for label, ds, expected in (('Bae', bae, [(42, 56, 72)]), ('Nhan (held out)', nhan, [])):
        verify_unit_list(ds, 18)
        total, free = all_repairs(ds, 18)
        assert total == 191 and free == expected
        print(f'{label} at 18, {len(ds)} terms, {len(free)}/{total} triples free: {free}')
    assert set(nhan) & {42, 56, 72} == {42, 72}
    assert set(nhan) & {55, 60, 66, 180} == {55}
    # Independent six-denominator bound. d=1 is free. d=3 has an internal collision.
    def six(d):
        x = 18+d
        assert 18**2 % d == 0
        return (*(j*x for j in (3, 4, 5, 6, 20)), 18+18**2//d)
    assert len(set(six(3))) == 5
    assert set(nhan).isdisjoint(six(1))
    rebuilt = (set(nhan) - {18}) | set(six(1))
    verify_unit_list(rebuilt, 19)
    assert len(rebuilt) == 39
    print(f'  six-term repair {six(1)} on Nhan gives length {len(rebuilt)}')


def shared_factors():
    a, b, u, v = 8, 9, 15, 16
    n = a*b*u*v
    weights = (a*u, b*u, a*v)
    assert all(n % w == 0 for w in weights)
    added = tuple(n//w * sum(weights) for w in weights)
    assert len(set(added)) == 3 and mass(added) == F(1, n)
    # If (u,v)=(a,b), the middle and last weights coincide.
    assert len({a*a, b*a, a*b}) == 2
    x, y = 56 + 56*7//8, 56 + 56*8//7
    assert (x,y) == (105,120) and mass((x,y)) == F(1,56)
    print(f'At {n}, pairs (8,9),(15,16) share prime factors and give {added}.')


def duplicate_stress():
    cutoff = 32
    scales = range(8 * cutoff, 16 * cutoff + 1)
    common = lcm(*scales)
    p = scales[0]
    old = [cutoff + 1, 3*p, 6*p, common]
    normalized = [d // p for d in old if d % p == 0]
    assert all(common % t == 0 for t in scales)
    assert mass(normalized) < 1
    terms = normalized + [3, 6]
    assert mass(terms) < 2
    modes = []
    while len(set(terms)) != len(terms):
        d = min(v for v, multiplicity in Counter(terms).items() if multiplicity > 1)
        before = mass(terms)
        terms.remove(d)
        terms.remove(d)
        if d % 2:
            assert d >= 3
            modes.append('odd')
            terms.extend(((d+1)//2, d*(d+1)//2))
        else:
            modes.append('even')
            terms.append(d//2)
        assert mass(terms) == before
    repaired = [cutoff + 1, *(p*d for d in terms)]
    assert min(repaired) >= cutoff and len(set(repaired)) == len(repaired)
    assert mass(repaired) == mass(old) + F(1, 2*p)
    assert modes == ['odd', 'even']
    print(f'All {len(scales)} scales hit by one old denominator, '
          f'residual 1/{2*p}, carries {modes}, old/new sizes {len(old)}/{len(repaired)}.')


if __name__ == '__main__':
    small_optima()
    published_cutoff()
    shared_factors()
    duplicate_stress()
