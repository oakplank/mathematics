"""Private referee controls. Run with Python 3.10+ and its standard library."""

from fractions import Fraction
from itertools import product


def coupled_quadratic(x, y, denominator):
    """Return 100*denominator**2 times F(x/denominator, y/denominator)."""
    return 100 * denominator * (x + y) + (x + 2 * y) ** 2


def interval_image(ratio, depth):
    a, b = ratio.numerator, ratio.denominator
    anchors = [(0, 0)]
    scale = width = 1
    minimum = None
    checked = 0
    uniform_margin = 2 * ratio - (1 - ratio) * Fraction(28, 25)
    assert uniform_margin > 0
    for _ in range(depth):
        next_scale = b * scale
        next_width = a * width
        step = (b - a) * width
        children = []
        smallest_overlap = None
        for x, y in anchors:
            endpoints = []
            for dx, dy in product((0, step), repeat=2):
                cx, cy = b * x + dx, b * y + dy
                children.append((cx, cy))
                lower = coupled_quadratic(cx, cy, next_scale)
                upper = coupled_quadratic(cx + next_width, cy + next_width, next_scale)
                endpoints.append((lower, upper))
            endpoints.sort()
            assert endpoints[0][0] == b**2 * coupled_quadratic(x, y, scale)
            end = endpoints[0][1]
            for left, right in endpoints[1:]:
                overlap = end - left
                assert overlap >= 0
                if smallest_overlap is None or overlap < smallest_overlap:
                    smallest_overlap = overlap
                end = max(end, right)
            assert end == b**2 * coupled_quadratic(x + width, y + width, scale)
            checked += 1
        relative = Fraction(smallest_overlap * scale, 100 * next_scale**2 * width)
        assert relative >= uniform_margin
        minimum = relative if minimum is None else min(minimum, relative)
        anchors, scale, width = children, next_scale, next_width
    assert Fraction(coupled_quadratic(1, 1, 1), 100) == Fraction(209, 100)
    print(f"rank-one quadratic, r={ratio}: {checked:,} parent squares, "
          f"minimum tested overlap/parent side={minimum}, "
          f"all-scale lower bound={uniform_margin}; image=[0,209/100]")


def digits_value(digits, base):
    value = 0
    for digit in digits:
        value = base * value + digit
    return value


def product_sublevel():
    base = 5
    checked = 0
    for depth in range(1, 9):
        den = base**depth
        words = [(digits_value(digits, base), 2**digits.count(0))
                 for digits in product((0, 4), repeat=depth)]
        total = 0
        for x, p in words:
            for y, q in words:
                # The infinite-tail rectangle lies on one side of xy=5^-depth.
                if (x+1)*(y+1) <= den:
                    total += p*q
                else:
                    assert x*y > den
                checked += 1
        exact = Fraction(total, 3**(2*depth))
        assert exact == Fraction(2, 3)**depth * (1 + Fraction(depth, 3))
    print(f"zero-slab xy: {checked:,} full-tail rectangles across depths 1..8; "
          f"exact mass at u=5^-8 is {exact}")


def cubic_gradient(point):
    x, y, z, u, v = point
    return (u*u, u*v, v*v, 2*x*u + y*v, y*u + 2*z*v)


def tangent_projections(point, base, depth):
    coefficients = cubic_gradient(point)
    prefixes = [digits_value(ds, base) for ds in product((0, base - 1), repeat=depth)]
    sums = sorted({sum(a * b for a, b in zip(coefficients, parts))
                   for parts in product(prefixes, repeat=5)})
    minimum = min(right - left for left, right in zip(sums, sums[1:]))
    return len(prefixes)**5, len(sums), minimum


def perazzo():
    # Each address is completed by an infinite string of zeros in 1+C_17.
    base = 17
    addresses = ("00101", "01101", "10110", "01011", "11010")
    unit = base**len(addresses[0])
    point = tuple(unit + digits_value([16 * int(ch) for ch in w], base) for w in addresses)
    x, y, z, u, v = point
    matrix = (
        (0, 0, 0, 2*u, 0), (0, 0, 0, v, u), (0, 0, 0, 0, 2*v),
        (2*u, v, 0, 2*x, y), (0, u, 2*v, y, 2*z),
    )
    kernel = (v*v, -2*u*v, u*u, 0, 0)
    assert all(sum(s*t for s, t in zip(row, kernel)) == 0 for row in matrix)
    assert 16 * u*u * v*v > 0  # determinant on rows and columns x,z,u,v
    assert 2**4 < base < 2**5
    assert 10**10 > base**2 * 7**7 * 3**3  # sum of Shannon dimensions > 1
    assert 50**5 < base * 29**5  # sum of correlation dimensions < 1
    # M=16 thins the first two coordinates by one sixteenth.
    assert 10**(10*78) > base**160 * (7**7 * 3**3)**78
    # The simpler version can thin all five by one sixteenth.
    assert 10**(10*75) > base**160 * (7**7 * 3**3)**75
    assert Fraction(cubic_gradient(point)[1], cubic_gradient(point)[0]) == Fraction(v, u)
    for depth in (2, 3):
        tuples, distinct, step = tangent_projections(point, base, depth)
        _, symmetric, _ = tangent_projections((1, 1, 1, 1, 1), base, depth)
        assert distinct == tuples and symmetric < distinct
        physical_gap = Fraction(step, unit**2 * base**depth)
        print(f"five-variable cubic, prefix depth {depth}: {distinct:,}/{tuples:,} "
              f"distinct tangent outputs at the digit witness, smallest gap={physical_gap}; "
              f"{symmetric:,} at (1,1,1,1,1)")
    print("five base-17 factors: all four-factor support sums < 1; "
          "five Shannon dimensions > 1 even after thinning all five at M=16; five D2 dimensions < 1")


def conditional_ratio():
    # Condition a three-digit word on containing at least one high digit.
    # The physical coordinates are 1+C_17 with masses 7/10 and 3/10.
    base = 17
    options = []
    for word in product((0, 1), repeat=3):
        ones = sum(word)
        if ones:
            value = digits_value([16*d for d in word], base)
            options.append((value, 7**(3-ones) * 3**ones))
    normalizer = sum(weight for _, weight in options)
    assert normalizer == 657
    # Three consecutive words with flags good, bad, good. Bad is 000.
    denom = base**9
    prefixes = [(denom + first * base**6 + last, p*q)
                for first, p in options for last, q in options]
    max_mass = Fraction(max(p for _, p in prefixes), normalizer**2)
    collision = Fraction(sum(p*p for _, p in prefixes), normalizer**4)
    assert max_mass == Fraction(49, 219)**2
    assert len({value for value, _ in prefixes}) == 49
    centers = {Fraction(v, u) for u, _ in prefixes[::5] for v, _ in prefixes[::7]}
    centers.update((Fraction(1), Fraction(3, 2), Fraction(7, 8)))
    for center in centers:
        low = center - Fraction(1, denom)
        high = center + Fraction(1, denom)
        covered = 0
        for u, p in prefixes:
            matches = 0
            for v, q in prefixes:
                # True v/u ranges from v/(u+1) to (v+1)/u across the tail box.
                if ((v+1)*low.denominator >= u*low.numerator and
                        v*high.denominator <= (u+1)*high.numerator):
                    matches += 1
                    covered += p*q
            assert matches <= 1
        mass = Fraction(covered, normalizer**4)
        assert mass <= max_mass
        if center == 1:
            assert mass == collision
    print(f"conditioned cubic ratio v/u: {len(centers)} tail-inclusive centers, "
          f"2,401 pairs per center, maximum permitted mass={max_mass}; "
          f"exact probability of |v/u-1| <= 17^-9 is {collision}")


def quotient_controls():
    base, active, count = 173, 3, 5
    digits = [(a-c, b-c, e) for a, b, c in product(range(count), repeat=active)
              for e in (0, 1)]
    branches = set(digits)
    assert len(digits) == 250 and len(branches) == 122
    assert len(branches) == 2 * (count**3 - (count-1)**3)
    assert 2*(2*count-1)**2 < base < len(digits)
    quotient = {(base*a+x, base*b+y, base*c+z)
                for a, b, c in branches for x, y, z in branches}
    assert len(quotient) == len(branches)**2
    # Q(A,B,C)=A^2 + B(1+C) + C^2 on actual two-level quotient points.
    den = base**2
    values = {a*a + b*(den+c) + c*c for a, b, c in quotient}
    print(f"lost direction (2,-3,5,0): {len(digits)} one-level tuples, "
          f"{len(branches)} quotient symbols < base {base}; "
          f"{len(digits)**2:,} two-level tuples, {len(quotient):,} quotient vectors, "
          f"{len(values):,} nonlinear outputs")
    for bits in (6, 200):
        base, count = 2**bits, 2**(bits-2)
        quotient_size = 2*count-1
        assert 2*quotient_size < base < count**2
        dim_sum = Fraction(2*(bits-2), bits)
        print(f"two active coefficients: base 2^{bits}, input dimension sum={dim_sum}, "
              f"null-cover ratio=(2^{bits-1}-1)/2^{bits} < 1/2")


def manuscript_controls():
    base = 257
    digits = range(8)
    two_digits = [base*a+b for a, b in product(digits, repeat=2)]
    first = {(x-y, z-y) for x, y, z in product(digits, repeat=3)}
    second = {(x-y, z-y) for x, y, z in product(two_digits, repeat=3)}
    outputs = {a*a+b*b for a, b in second}
    assert (len(first), len(second), len(outputs)) == (169, 28561, 5499)
    # Gradients of (x+2y)^3+3x-y+z^4 at 0, e1, e3.
    def grad(x, y, z):
        return (3*(x+2*y)**2+3, 6*(x+2*y)**2-1, 4*z**3)
    rows = [grad(0, 0, 0), grad(1, 0, 0), grad(0, 0, 1)]
    (a, b, c), (d, e, f), (g, h, i) = rows
    assert a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g) == 84
    print("manuscript replay: determinant 84; base 257, 262,144 raw tuples, "
          "169 quotient symbols, 28,561 two-level vectors and 5,499 nonlinear values")


if __name__ == "__main__":
    interval_image(Fraction(2, 5), 7)
    interval_image(Fraction(3, 8), 7)
    product_sublevel()
    perazzo()
    conditional_ratio()
    quotient_controls()
    manuscript_controls()
    print("All exact controls passed.")
