"""Exact exceptional parameters for a right angle between equal pentagon edges."""

from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
import sys
from time import perf_counter

from flint import fmpq_poly, fmpz_poly

from pentagon_ambiguity import Plane, add, difference, sub


Z = fmpz_poly([0, 1])
ZERO = fmpz_poly([])
W = 1 + Z**2
Q = 1 - 4*Z + 5*Z**2
RAD = (3 + 4*Z - Z**2) * Q


def scalar(a, b=0):
    return (ZERO+a, ZERO+b)


PLANE = Plane(RAD)
SCALE = 2*W*Q
POINTS = [
    (scalar(0), scalar(0)), (scalar(SCALE), scalar(0)), (scalar(SCALE), scalar(SCALE)),
    (scalar(2*Q, W-2*Z), scalar((W+2*Z)*Q, -2*Z**2)),
    (scalar(2*(1-Z**2)*Q), scalar(4*Z*Q)),
]
DIAGONALS = [(0, 2), (0, 3), (1, 3), (1, 4), (2, 4)]
SQUARES = [scalar(SCALE**2)] + [PLANE.norm(difference(POINTS[i], POINTS[j])) for i, j in DIAGONALS]


def norm_to_polynomial(x):
    a, b = x
    return a*a - RAD*b*b


def primitive_key(poly):
    cs = poly.coeffs()
    div = poly.content() if cs[-1] > 0 else -poly.content()
    return tuple(int(c // div) for c in cs)


def residuals(anchors, plane=PLANE, points=POINTS, squares=SQUARES):
    i, j, k, l = anchors
    u, v, w = [difference(points[s], points[i]) for s in (j, k, l)]
    det = plane.cross(u, v)
    den = add(det, det)
    den2 = plane.mul(den, den)
    scaled_w = tuple(plane.mul(den, x) for x in w)
    targets = [plane.mul(den2, r) for r in squares]
    gu, gv = plane.norm(u), plane.norm(v)
    for a, b, c in product(range(6), repeat=3):
        g = add(gu, sub(squares[a], squares[b]))
        h = add(gv, sub(squares[a], squares[c]))
        num = (sub(plane.mul(g, v[1]), plane.mul(h, u[1])),
               sub(plane.mul(h, u[0]), plane.mul(g, v[0])))
        left = sub(plane.norm(num), targets[a])
        last_square = plane.norm(difference(num, scaled_w))
        for d, target in enumerate(targets):
            yield (a, b, c, d), left, sub(last_square, target)


def metric_residuals(anchors, plane=PLANE, points=POINTS, squares=SQUARES):
    """Use a triangle Gram determinant and the affine relation of four centers."""
    centers = [points[i] for i in anchors]
    weights = []
    for i in range(4):
        a, b, c = [p for j, p in enumerate(centers) if j != i]
        area = plane.cross(difference(b, a), difference(c, a))
        weights.append(tuple(-x for x in area) if i % 2 else area)
    rhs = plane.zero
    for weight, pt in zip(weights, centers):
        rhs = add(rhs, plane.mul(weight, plane.norm(pt)))
    weighted = [[plane.mul(weight, r) for r in squares] for weight in weights]
    # Centers 2, 3 and 1 give a different three-circle test from the coordinate verifier.
    length = plane.norm(difference(centers[3], centers[2]))
    width = plane.norm(difference(centers[1], centers[2]))
    chord = plane.norm(difference(centers[3], centers[1]))
    twice_dot = sub(add(length, width), chord)
    area4 = sub(tuple(4*x for x in plane.mul(length, width)), plane.mul(twice_dot, twice_dot))
    for b, c, d in product(range(6), repeat=3):
        g = add(length, sub(squares[c], squares[d]))
        h = add(width, sub(squares[c], squares[b]))
        gram = sub(add(plane.mul(width, plane.mul(g, g)), plane.mul(length, plane.mul(h, h))),
                   add(plane.mul(twice_dot, plane.mul(g, h)), plane.mul(area4, squares[c])))
        partial = sub(add(add(weighted[1][b], weighted[2][c]), weighted[3][d]), rhs)
        for a in range(6):
            yield (a, b, c, d), gram, add(partial, weighted[0][a])


def census(four_sets, equations=residuals):
    factors = defaultdict(list)
    factorizations = {}
    persistent = []
    for anchors in four_sets:
        for radii, left, right in equations(anchors):
            g = norm_to_polynomial(left).gcd(norm_to_polynomial(right))
            g = g.gcd(left[0]*right[1] - left[1]*right[0])
            if not g:
                assert left == right == scalar(0)
                persistent.append((anchors, radii))
                continue
            if g.degree() <= 0:
                continue
            key = primitive_key(g)
            if key not in factorizations:
                factorizations[key] = [
                    primitive_key(f) for f, _ in fmpz_poly(list(key)).factor()[1]
                ]
            for factor in factorizations[key]:
                factors[factor].append((anchors, radii, left, right))
    return persistent, factors


def validity_conditions():
    nonzero = [scalar(SCALE), *SQUARES]
    nonzero.extend(sub(a, b) for a, b in combinations(SQUARES, 2))
    for a, b, c in combinations(POINTS, 3):
        nonzero.append(PLANE.cross(difference(b, a), difference(c, a)))
    for a, b, c, d in combinations(POINTS, 4):
        u, v, w = [difference(p, d) for p in (a, b, c)]
        terms = [PLANE.mul(PLANE.norm(u), PLANE.cross(v, w)),
                 PLANE.mul(PLANE.norm(v), PLANE.cross(w, u)),
                 PLANE.mul(PLANE.norm(w), PLANE.cross(u, v))]
        nonzero.append(add(add(terms[0], terms[1]), terms[2]))
    return nonzero


def specialize(factor, rows, min_count=4):
    modulus = fmpq_poly(list(factor))
    def reduced(x):
        return tuple(fmpq_poly(p) % modulus for p in x)
    rad = fmpq_poly(RAD) % modulus
    conditions = [reduced(value) for value in validity_conditions()]
    if any(not a and not b for a, b in conditions):
        return []
    tests = [(anchors, radii, reduced(left), reduced(right))
             for anchors, radii, left, right in rows]
    branches = [fmpq_poly()] if not rad else [None]
    if rad:
        expressions = conditions + [p for _, _, l, r in tests for p in (l, r)]
        for a, b in expressions:
            if b and not ((a*a - rad*b*b) % modulus):
                gcd, inverse, _ = b.xgcd(modulus)
                assert gcd == 1
                root = (-a*inverse) % modulus
                assert (root*root - rad) % modulus == 0
                branches = [root, -root]
                break
    result = []
    for root in branches:
        def vanishes(x):
            a, b = x
            if root is None:
                return not a and not b
            return not ((a + b*root) % modulus)
        if any(vanishes(c) for c in conditions):
            continue
        valid = [(anchors, radii) for anchors, radii, l, r in tests
                 if vanishes(l) and vanishes(r)]
        if len(valid) >= min_count:
            result.append((root, valid))
    return result


def coordinate_fields(factor, root):
    """Split all pairs (z, radical) above an irreducible parameter polynomial."""
    import sympy as sp
    from flint import fmpq
    z_poly = fmpq_poly([0, 1])
    if root is not None:
        yield fmpq_poly(list(factor)), z_poly, root
        return
    z, u, t = sp.symbols("z u t")
    f = sum(c*z**i for i, c in enumerate(factor))
    rad = (3+4*z-z**2)*(1-4*z+5*z**2)
    def as_poly(expr):
        coeffs = sp.Poly(expr, t, domain=sp.QQ).all_coeffs()[::-1]
        return fmpq_poly([fmpq(int(c.p), int(c.q)) for c in coeffs])
    for slope in range(1, 20):
        basis = list(sp.groebner([f, u*u-rad, t-z-slope*u], z, u, t, domain=sp.QQ))
        if len(basis) != 3:
            continue
        zexpr, uexpr = (z-basis[0]).expand(), (u-basis[1]).expand()
        if not (zexpr.free_symbols | uexpr.free_symbols | basis[2].free_symbols) <= {t}:
            continue
        minimal = as_poly(basis[2])
        if minimal.degree() != 2*(len(factor)-1) or minimal.gcd(minimal.derivative()).degree() != 0:
            continue
        for modulus, exponent in minimal.factor()[1]:
            assert exponent == 1
            zv, uv = as_poly(zexpr) % modulus, as_poly(uexpr) % modulus
            assert fmpq_poly(list(factor))(zv) % modulus == 0
            assert (uv*uv-fmpq_poly(RAD)(zv)) % modulus == 0
            assert (zv+slope*uv-z_poly) % modulus == 0
            yield modulus, zv, uv
        return
    raise ArithmeticError("No separating projection")


def metric_audit(points, lengths, modulus, templates, *, y_weight=1):
    """Place a named four-spoke site in an oblique frame and test metric determinants."""
    def dist(a, b):
        x, y = a[0]-b[0], a[1]-b[1]
        return (x*x+y_weight*y*y) % modulus
    def in_general(sites):
        for a, b, c in combinations(sites, 3):
            u, v, w = dist(a, b), dist(a, c), dist(b, c)
            if not ((4*u*v-(u+v-w)**2) % modulus):
                return False
        for a, b, c, d in combinations(sites, 4):
            x, y, z = dist(a,b)*dist(c,d), dist(a,c)*dist(b,d), dist(a,d)*dist(b,c)
            if not ((x*x+y*y+z*z-2*x*y-2*x*z-2*y*z) % modulus):
                return False
        return True
    placed = {}
    for anchors, labels in templates:
        a, b, _, origin = [points[i] for i in anchors]
        ra, rb, _, r = [lengths[i] for i in labels]
        s, t = dist(a,origin), dist(b,origin)
        twice_dot = s+t-dist(a,b)
        denom = (4*s*t-twice_dot**2) % modulus
        gcd, inv, _ = denom.xgcd(modulus)
        assert gcd == 1
        g, h = s+r-ra, t+r-rb
        alpha = ((2*t*g-twice_dot*h)*inv) % modulus
        beta = ((2*s*h-twice_dot*g)*inv) % modulus
        site = tuple((o+alpha*(av-o)+beta*(bv-o)) % modulus for o, av, bv in zip(origin, a, b))
        distances = [dist(site, p) for p in points]
        assert all(distances[i] == lengths[k] for i, k in zip(anchors, labels))
        if in_general(points+[site]):
            placed[tuple(tuple(x.coeffs()) for x in site)] = (site, sum(x in lengths for x in distances))
    best = 0
    for count in range(min(5, len(placed))+1):
        for group in combinations(placed.values(), count):
            if in_general(points+[p for p, _ in group]):
                best = max(best, sum(n-3 for _, n in group))
    return len(placed), best


def exterior_points(modulus, z, radical, templates):
    def value(number):
        a, b = [fmpq_poly(poly)(z) for poly in number]
        return (a+b*radical) % modulus
    points = [tuple(value(x) for x in pt) for pt in POINTS]
    lengths = [value(r) for r in SQUARES]
    return check_exterior_points(modulus, points, lengths, templates)


def check_exterior_points(modulus, points, lengths, templates, *, y_weight=1):
    # Reuse the independent squared-metric circle solver from the earlier seven-site work.
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "rare-distances" / "six-distance-cores"))
    from rigid import Plane as MetricPlane, ONE, ZERO as QZERO, hkey, positive_embeddings
    plane = MetricPlane((ONE, QZERO, y_weight*ONE), modulus)
    if not positive_embeddings(modulus, ONE):
        return None
    assert len(set(map(hkey, lengths))) == 6 and plane.general(points)
    placements = {}
    for site in plane.candidates(points, lengths):
        key = tuple(map(hkey, site))
        if key in placements:
            continue
        distances = [plane.distance(site, q) for q in points]
        hits = sum(x in lengths for x in distances)
        if hits >= 4 and all(distances) and plane.general([*points, site]):
            placements[key] = (site, hits)
    scores = []
    for count in range(min(5, len(placements))+1):
        for chosen in combinations(placements.values(), count):
            score = sum(hits-3 for _, hits in chosen)
            if plane.general(points+[pt for pt, _ in chosen]):
                scores.append(score)
    outcome = len(placements), max(scores)
    assert metric_audit(points, lengths, modulus, templates, y_weight=y_weight) == outcome
    return outcome


def classification(first, equations, min_count=4):
    groups = list(combinations(range(5), 4))
    start = perf_counter()
    persistent, factors = census(groups[:1] if first else groups, equations)
    # The identically successful rows locate the fifth original vertex.
    for anchors, radii in persistent:
        other = next(i for i in range(5) if i not in anchors)
        for center, label in zip(anchors, radii):
            assert PLANE.norm(difference(POINTS[center], POINTS[other])) == SQUARES[label]
    assert len(persistent) == (1 if first else 5)
    print("Persistent templates:", persistent)
    eligible = {f: rows for f, rows in factors.items() if len(rows) >= min_count}
    print("Distinct irreducible factors:", len(factors), f"with at least {min_count} assignments:", len(eligible))
    print("Degrees of these factors:", sorted(Counter(len(f)-1 for f in eligible).items()))
    real_cases = []
    if not first:
        for factor, rows in sorted(eligible.items(), key=lambda item: (len(item[0]), item[0])):
            for branch, hits in specialize(factor, rows, min_count):
                print("Surviving factor", factor, "radical", branch, "templates", len(hits))
                for modulus, z, u in coordinate_fields(factor, branch):
                    outcome = exterior_points(modulus, z, u, hits)
                    print("  field degree", modulus.degree(), "exterior points and excess", outcome)
                    if outcome is not None:
                        real_cases.append((factor, modulus.degree(), outcome))
                        assert outcome[1] < min_count, "A real case still meets the target score"
    print("Elapsed seconds:", round(perf_counter()-start, 2))
    return sorted(real_cases)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled to check the proof.")
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--first", action="store_true", help="time one four-center support")
    parser.add_argument("--minimum", type=int, choices=(3, 4), default=4)
    args = parser.parse_args()
    print("Coordinate equations")
    main_cases = classification(args.first, residuals, args.minimum)
    print("Gram determinant and affine relation")
    audit_cases = classification(args.first, metric_residuals, args.minimum)
    assert audit_cases == main_cases
    if not args.first:
        if args.minimum == 4:
            assert Counter(outcome for _, _, outcome in main_cases) == {(0, 0): 2, (4, 2): 2}
        print("All terminal scores:", sorted(Counter(outcome[1] for _, _, outcome in main_cases).items()))
        print("PASS. No core with a right angle between two cycle edges can extend.")
