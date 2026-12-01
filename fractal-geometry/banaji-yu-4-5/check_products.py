"""Exact finite referee controls. Run with Python 3.10 or later. No packages."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod


def prefix_law(base, symbols, length, positions):
    """Integer numerators over base**length and unnormalized integer masses."""
    selected = set(positions)
    law = {0: 1}
    for j in range(length):
        choices = symbols if j in selected else [(0, 1)]
        new = Counter()
        for old, mass in law.items():
            for digit, weight in choices:
                new[old * base + digit] += mass * weight
        law = new
    return law


def convolve(left, right):
    out = Counter()
    for x, wx in left.items():
        for y, wy in right.items():
            out[x + y] += wx * wy
    return out


def dimension_checks():
    # Bounds on d=log(count)/log(base) are exact comparisons of positive powers.
    for b in (5, 6, 7):
        assert 2**2 < b < 2**3
    assert 2**5 > 5**2 and 2**8 > 6**3
    for b, lower, last_lower in [(5, F(2, 5), F(1, 3)), (6, F(3, 8), F(2, 5))]:
        cert = 2 * F(7, 8) * lower + last_lower
        assert cert > 1
        last = 7 if b == 5 else 5
        print(f"mixed bases {(b, b*b, last)}, counts (2,4,2): "
              f"every pair < 1, thick triple > {cert}")
    effective = F(25, 13)  # 1 / ((3/5)**2 + (2/5)**2)
    assert effective**2 < 5 and effective**11 > 5**4
    assert F(5, 3)**3 < 5
    print("three base-5 factors, weights (3/5,2/5): "
          "every D2 pair < 1; thick (11/4)D2 > 1; 3D_infinity < 1")


def mask_checks():
    tested = 0
    systems = [(5, [(0, 3), (4, 2)], 12, range(8)),
               (25, [(0, 9), (4, 6), (20, 6), (24, 4)], 8, [0]),
               (7, [(0, 1), (6, 1)], 11, [0, 3, 6])]
    for base, symbols, length, phases in systems:
        full = prefix_law(base, symbols, length, range(length))
        for phase in phases:
            thin = [j for j in range(length) if (j + phase) % 8 == 0]
            thick = set(range(length)) - set(thin)
            a = prefix_law(base, symbols, length, thin)
            b = prefix_law(base, symbols, length, thick)
            assert sum(a.values()) * sum(b.values()) == sum(full.values())
            assert convolve(a, b) == full
            tested += len(full)
    print(f"thin+thick prefix laws: {tested:,} atom weights matched, including shifted masks")


def aligned_depth(n, block_base):
    physical = 1 << n
    power, depth = 1, 0
    while power * block_base <= physical:
        power *= block_base
        depth += 1
    return depth, F(physical, power)


def phase_checks():
    tests = reset_failures = 0
    for base in (5, 25, 7, 6, 36, 2):
        block_base = base**8
        levels = [aligned_depth(n, block_base) for n in range(181)]
        for n in range(121):
            j, w = levels[n]
            assert 1 <= w < block_base
            for length in range(1, 61):
                j_next, w_next = levels[n + length]
                inc = j_next - j
                assert w / block_base**inc == w_next / (1 << length)
                reset_failures += inc != levels[length][0]
                tests += 1
    assert reset_failures > 0
    print(f"absolute depth and tail scale identities: {tests:,}; "
          f"resetting the floor on every step fails {reset_failures:,}")


def algebraic_separation():
    # Shift the three K5 sets to put (1,sqrt(2),sqrt(3)) at one log-gradient.
    # N(a+b*sqrt(2)+c*sqrt(3)) = (a*a+2*b*b-3*c*c)**2 - 8*a*a*b*b.
    for length in (3, 4):
        words = prefix_law(5, [(0, 1), (4, 1)], length, range(length))
        diffs = sorted({a - b for a in words for b in words})
        assert len(diffs) == 3**length
        resonant = checked = 0
        min_norm = None
        for a, b, c in product(diffs, repeat=3):
            if a == b == c == 0:
                continue
            value = (a*a + 2*b*b - 3*c*c)**2 - 8*a*a*b*b
            assert value != 0
            checked += 1
            min_norm = abs(value) if min_norm is None else min(abs(value), min_norm)
            resonant += a + b + c == 0
        assert resonant > 0
        print(f"three base-5 factors, depth {length}: {checked:,} nonzero difference vectors, "
              f"min absolute integer norm {min_norm}; "
              f"{resonant:,} vectors collapse at the equal gradient")


def finite_word(digits, n, seed):
    return tuple(digits[(j*j + 7*j + seed + j//3) % len(digits)] for j in range(n))


def value(base, word):
    n = 0
    for d in word:
        n = n * base + d
    return F(n, base**len(word))


def input_to_output(bases):
    # All coordinates are in 1+K. Complete the finite words by the zero symbol.
    n, block = 240, 8
    h, R = F(1, 2**n), 2**360
    terms, exact_samples, centers = [], [], []
    for i, b in enumerate(bases):
        root = bases[0]
        digits = (0, root - 1, root*(root-1), b-1) if i == 1 else (0, b-1)
        depth, aspect = aligned_depth(n, b**block)
        cut = depth * block
        word = finite_word(digits, cut + 11, i + 1)
        x = 1 + value(b, word)
        z = 1 + value(b, word[:cut])
        tail = value(b, word[cut:])
        if i < 2:
            v = value(b, tuple(d if j % block == 0 else 0 for j, d in enumerate(word[cut:])))
            t = value(b, tuple(d if j % block else 0 for j, d in enumerate(word[cut:])))
            assert tail == v + t
        assert x == z + h*aspect*tail and z <= x <= 2
        terms.append((x-z)/z)
        exact_samples.append(x)
        centers.append(z)
    P = prod(exact_samples)
    assert P == prod(centers)*prod(1+t for t in terms)
    # For 0 <= t <= 1, t^2/2-t^3/3 <= t-log(1+t)
    #                          <= t^2/2-t^3/3+t^4/4, by alternating remainders.
    lower = sum(t*t/2-t**3/3 for t in terms)
    upper = lower + sum(t**4/4 for t in terms)
    assert 0 < lower <= upper <= sum(t*t/2 for t in terms) and R*upper < 1
    exponent = 0
    while R*upper <= F(1, 1 << (exponent+1)):
        exponent += 1
    print(f"raw mixed words {bases}, R=2^360, h=2^-240: exact product/prefix/tail "
          f"identity; R times log-linearization error <= 2^-{exponent}")


def spectral_unit_cover(base, lo, hi):
    """Outer cover for |Fourier|>1/sqrt(2), Bernoulli digits {0,1}."""
    retained = set()
    for left in range(lo, hi):
        power = base
        while power <= 4*hi:
            # One entire unit cell lies in the bad quarter-to-three-quarters band.
            residue = left % power
            if 4*residue >= power and 4*(residue+1) <= 3*power:
                break
            power *= base
        else:
            retained.add(left)
    return retained


def spectral_and_angle_checks():
    U, b, c = 512, 5, 7
    left = spectral_unit_cover(b, U//2, 2*U)
    right = spectral_unit_cover(c, U//2, 2*U)
    reference = (b**4, c**3)
    # At these powers |Fourier| >= 1 - pi^2/(2*(base^2-1)).
    # cos(x)>=1-x*x/2 and prod(1-u_j)>=1-sum(u_j) suffice.
    for integer, base, cover in zip(reference, (b, c), (left, right)):
        assert integer in cover and (1 - F(5, base**2-1))**2 > F(1, 2)
    intervals = []
    for s, t in product(left, right):
        lo, hi = F(t, s+1), F(t+1, s)
        assert hi-lo <= F(10, U)
        intervals.append((lo, hi))
    assert any(lo <= F(reference[1], reference[0]) <= hi for lo, hi in intervals)
    print(f"continuous high-spectrum outer cover [256,1024], bases 5/7: "
          f"{len(left)} and {len(right)} unit intervals; "
          f"{len(intervals):,} ratio windows, each width <= 10/U; "
          "true large-transform witness (625,343)")

    # A single witnessed window tests transport from atomic directions to the full
    # independent laws, on every child, including children straddling the window.
    s, t = reference
    window = F(2*t-1, 2*s+1), F(2*t+1, 2*s-1)
    max_side = F(1, U**2)
    caps = []
    for base in (b, c):
        depth = 0
        while base**depth < U**2:
            depth += 1
        q = base**depth
        words = prefix_law(base, [(0,1), (base-1,1)], depth, range(depth))
        caps.append(([F(q+v, q) for v in sorted(words)], F(1, q)))
    (xs, dx), (ys, dy) = caps
    exact_hits = possible = 0
    for x, y in product(xs, ys):
        center = x/y
        lo, hi = x/(y+dy), (x+dx)/y
        assert lo <= center <= hi and hi-lo <= 3*max_side
        if window[0] <= center <= window[1]:
            exact_hits += 1
            assert window[0]-3*max_side <= lo and hi <= window[1]+3*max_side
        possible += lo <= window[1] and hi >= window[0]
    # A bound after conditioning on y, using every possible actual y in [1,2].
    width = 2*(window[1]-window[0]+6*max_side) + dx
    first = bound = 0
    for last, x in enumerate(xs):
        while x-xs[first] > width:
            first += 1
        bound = max(bound, last-first+1)
    total = len(xs)*len(ys)
    assert exact_hits <= possible and F(exact_hits, total) <= F(bound, len(xs))
    print(f"prefix transport: {total:,} boxes, {exact_hits} flagged centers, "
          f"{possible} boxes meeting witnessed window; mass <= {bound}/{len(xs)} "
          "by conditioning on the second coordinate")
    guard = 1 + 3*dx/4, 1 + 3*dx/4 + F(1, U)
    # For the two zero prefixes, the true endpoints x=1+dx, y=1 occur
    # by completing with maximal x-digits and zero y-digits.
    assert 1 < guard[0] < 1+dx < guard[1]
    straddlers = sum(
        not (guard[0] <= x/y <= guard[1])
        and x/(y+dy) <= guard[1] and (x+dx)/y >= guard[0]
        for x, y in product(xs, ys)
    )
    assert straddlers > 0
    print(f"endpoint guard window: {straddlers} more boxes meet it than have "
          "centers in it; an actual infinite-tail endpoint lies in the window")


def difference_anti_concentration():
    # Biased law with a heavy prefix. Compare shifted correlation with the
    # dyadic bin collision sum without testing a selected favorable center.
    L = prefix_law(5, [(0,3), (4,2)], 4, range(4))
    joint = Counter()
    for (a, u), (b, v), (c, w) in product(L.items(), repeat=3):
        joint[5*a+7*b+11*c] += u*v*w
    assert sum(joint.values()) == 5**12
    checked = 0
    for width in (1, 7, 29, 61, 127):
        bins = Counter()
        for x, mass in joint.items():
            bins[x//width] += mass
        squares = sum(m*m for m in bins.values())
        # Exact correlation at all translated bin offsets; this is the Cauchy
        # step used to pass from the ordinary square sum to arbitrary centers.
        offsets = Counter()
        for i, pi in bins.items():
            for j, pj in bins.items():
                offsets[i-j] += pi*pj
        assert offsets[0] == squares and max(offsets.values()) == squares
        assert sum(offsets.values()) == sum(joint.values())**2
        checked += len(offsets)
    print(f"weighted three-coordinate projection: {checked:,} translated bin "
          "correlations across five widths; maximum equals zero-shift square sum")


def exact_kernel_norms(scale, values):
    """Exact L1 and squared L2 for a signed step kernel applied to point masses."""
    width = 1/scale
    jumps = Counter()
    for value, mass in values:
        amplitude = scale*mass
        jumps[value] += amplitude
        jumps[value+width] -= 2*amplitude
        jumps[value+2*width] += amplitude
    height = norm1 = norm2_sq = F(0)
    points = sorted(jumps)
    for a, b in zip(points, points[1:]):
        height += jumps[a]
        norm1 += (b-a)*abs(height)
        norm2_sq += (b-a)*height*height
    return norm1, norm2_sq


def affine_kernel_check():
    h, shift, R = F(3, 32), F(-19, 7), F(31)
    law = [(F(1, 20), F(2, 9)), (F(1, 7), F(4, 9)), (F(1, 5), F(3, 9))]
    output_law = [(shift+h*x, mass) for x, mass in law]
    norm1, norm2_sq = exact_kernel_norms(R*h, law)
    assert exact_kernel_norms(R, output_law) == (norm1, norm2_sq/h)
    assert 0 < norm1 < 2
    print(f"affine signed-kernel control: both L1 norms = {norm1}; "
          f"squared L2 ratio = 1/h = {1/h}")


def hessian_checks():
    # G(x,y,z)=xy+z*z/2+(x-1)**3/6 on |x-1|<=1/8.
    # A=D^2G at x=1 swaps the first two coordinates and fixes the third.
    tested = 0
    for d in product(range(-8, 9), repeat=3):
        if not any(d):
            continue
        a = (d[1], d[0], d[2])
        j = max(range(3), key=lambda i: abs(a[i]))
        bound = F(7, 8)*max(map(abs, d))
        for offset in (F(-1, 8), F(1, 8)):
            deriv = (a[0]+offset*d[0], a[1], a[2])[j]
            assert deriv*a[j] > 0 and abs(deriv) >= bound
        tested += 1
    print(f"coupled Hessian: sign and lower derivative >= 7/8 ||d||_inf "
          f"at both box faces for {tested:,} directions")

    def grad(point):
        x, y, z = point
        return (y+(x-1)**2/2, x, z)

    # For d=(1,0,0), opposite x offsets give the same scalar gradient.
    # Changing y at x=1 gives exactly the signed input displacement.
    small = F(1, 8)
    assert grad((1-small, F(0), F(0)))[0] == grad((1+small, F(0), F(0)))[0]
    assert grad((F(1), small, F(0)))[0] - grad((F(1), -small, F(0)))[0] == 2*small

    vals = [F(1) + F(x, 8*5**3)
            for x in sorted(prefix_law(5, [(0, 1), (4, 1)], 3, range(3)))]
    directions = [(F(-v), F(1), F(0)) for v in (-3, 0, F(5, 7), 1, 4)]
    directions += [(F(3), F(5), F(-9)), (F(1), F(0), F(0))]
    gaps = 0
    for d in directions:
        a = (d[1], d[0], d[2])
        j = max(range(3), key=lambda i: abs(a[i]))
        others = [i for i in range(3) if i != j]
        for y, z in product(vals, repeat=2):
            point = [F(0)]*3
            point[others[0]], point[others[1]] = y, z
            scalars = []
            for x in vals:
                point[j] = x
                scalars.append(sum(component*g for component, g in zip(d, grad(point))))
            for left, right, lo, hi in zip(scalars, scalars[1:], vals, vals[1:]):
                assert (right-left)*a[j] > 0
                assert abs(right-left) >= F(7, 8)*max(map(abs,d))*(hi-lo)
                gaps += 1
    print(f"conditional gradient values: {gaps:,} exact adjacent gaps checked, "
          "including ratio directions and a zero reference derivative")

    z = (F(1), F(9, 8), F(3, 2))
    step = (F(2, 25), F(-1, 49), F(3, 125))
    for pin in [z, (F(-3), F(2, 3), F(0)), (F(1), F(0), F(3, 2))]:
        true = sum((x+v-o)**2 for x, v, o in zip(z, step, pin))
        affine = sum((x-o)**2+2*(x-o)*v for x, v, o in zip(z, step, pin))
        assert true-affine == sum(v*v for v in step)
    print("squared-distance expansion: exact for three pins, including the "
          "center and a pin on two coordinate hyperplanes")


if __name__ == "__main__":
    dimension_checks()
    mask_checks()
    phase_checks()
    algebraic_separation()
    input_to_output((5,25,7))
    input_to_output((6,36,5))
    spectral_and_angle_checks()
    difference_anti_concentration()
    affine_kernel_check()
    hessian_checks()
    print("All exact finite controls passed.")
