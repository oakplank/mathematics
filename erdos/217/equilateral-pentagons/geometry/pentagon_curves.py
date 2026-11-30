"""Exact curve tests for a four-distance assignment on a variable equilateral pentagon."""

from collections import Counter
from itertools import combinations, product
from time import perf_counter

from flint import fmpq_mpoly_ctx, fmpz_mpoly_ctx

from pentagon_ambiguity import Plane, add, difference, sub
from right_angle_exceptions import DIAGONALS, metric_residuals

ring = fmpz_mpoly_ctx.get(("a", "b"), "lex")
a, b = ring.gens()
zero = ring.constant(0)
one = ring.constant(1)
p, q = 1 + a * a, 1 + b * b
h = p * q
j = h + 8 * b * (b - a)
rad = j * (4 * h - j)
scale = 2 * h * j
plane = Plane(rad)


def rational(value):
    return (zero + value, zero)


cx, cy = 2 * q, 2 * a * q
ex, ey = p * (1 - b * b), 2 * b * p
points = [
    (rational(0), rational(0)),
    (rational(scale), rational(0)),
    (rational(2 * j * cx), rational(2 * j * cy)),
    ((j * (cx + ex), cy - ey), (j * (cy + ey), ex - cx)),
    (rational(2 * j * ex), rational(2 * j * ey)),
]
squares = [rational(scale * scale)] + [
    plane.norm(difference(points[i], points[k])) for i, k in DIAGONALS
]
assert all(
    plane.norm(difference(points[i], points[(i + 1) % 5])) == squares[0]
    for i in range(5)
)


def equations(anchors, labels):
    origin = points[anchors[0]]
    u, v, w = [difference(points[i], origin) for i in anchors[1:]]
    r0, r1, r2, r3 = [squares[i] for i in labels]
    det = plane.cross(u, v)
    den = add(det, det)
    dsq = plane.mul(den, den)
    g, k = add(plane.norm(u), sub(r0, r1)), add(plane.norm(v), sub(r0, r2))
    num = (
        sub(plane.mul(g, v[1]), plane.mul(k, u[1])),
        sub(plane.mul(k, u[0]), plane.mul(g, v[0])),
    )
    diff = difference(num, tuple(plane.mul(den, t) for t in w))
    return sub(plane.norm(num), plane.mul(dsq, r0)), sub(
        plane.norm(diff), plane.mul(dsq, r3)
    )


def remove_collapsed_factors(poly):
    # p and q are positive at real parameters. A zero among the other factors
    # coincides with or aligns three vertices of the cycle.
    for factor in (p, q, a, b, j, 4 * h - j):
        while not poly % factor:
            poly = poly // factor
    return poly


def common_curve(left, right):
    constraints = projection_equations(left, right)
    raw = [x for x in constraints if x]
    if not raw:
        assert not any(left + right)
        return None
    raw.sort(key=lambda f: f.total_degree())
    gcd = remove_collapsed_factors(raw[0])
    for eq in raw[1:]:
        if gcd.total_degree() == 0:
            break
        gcd = gcd.gcd(eq)
    return gcd


def projection_equations(left, right):
    def norm(x):
        u, v = x
        return u * u - rad * v * v

    return [norm(left), norm(right), left[0] * right[1] - left[1] * right[0]]


def pilot():
    anchors = (0, 1, 2, 4)
    # D is a valid fourth-radius intersection, but is already one of the five sites.
    old = tuple(
        squares.index(plane.norm(difference(points[3], points[i]))) for i in anchors
    )
    assert common_curve(*equations(anchors, old)) is None
    print("Recovered the omitted original vertex identically with labels", old)
    for labels in ((1, 2, 4, 5), (0, 0, 0, 0), (5, 3, 1, 4)):
        start = perf_counter()
        curve = common_curve(*equations(anchors, labels))
        assert curve is not None
        factors = [str(f) for f, _ in curve.factor()[1]]
        print(
            "Labels",
            labels,
            "common curve factors",
            factors,
            "seconds",
            round(perf_counter() - start, 2),
        )
    # Check both choices of the square root at a separate exact parameter pair.
    import sympy as sp

    u, v = 2, 3
    rr = int(rad(u, v))
    assert rr > 0

    def normalize(t, root):
        return (int(t[0](u, v)) + int(t[1](u, v)) * root) / int(scale(u, v))

    def squared(p, q):
        return sp.simplify(sum((x - y) ** 2 for x, y in zip(p, q)))

    for sign in (-1, 1):
        root = sign * sp.sqrt(rr)
        sites = [tuple(normalize(t, root) for t in pt) for pt in points]
        assert all(squared(sites[i], sites[(i + 1) % 5]) == 1 for i in range(5))
        assert len({squared(p, q) for p, q in combinations(sites, 2)}) == 6
    print("Both circle intersections passed at a=2, b=3.")


def census(minimum=4, metric=False):
    curves = {}
    for anchors in combinations(range(5), 4):
        start = perf_counter()
        omitted = next(i for i in range(5) if i not in anchors)
        known = tuple(
            squares.index(plane.norm(difference(points[omitted], points[i])))
            for i in anchors
        )
        generic = []
        cases = (
            metric_residuals(anchors, plane, points, squares)
            if metric
            else (
                (labels, *equations(anchors, labels))
                for labels in product(range(6), repeat=4)
            )
        )
        for labels, left, right in cases:
            curve = common_curve(left, right)
            if curve is None:
                generic.append(labels)
            elif curve.total_degree() > 0:
                for f, _ in curve.factor()[1]:
                    key = str(f)
                    if key not in curves:
                        curves[key] = (f, [])
                    curves[key][1].append((anchors, labels))
        assert generic == [known]
        print(
            "Four centers",
            anchors,
            "cumulative factors",
            len(curves),
            "seconds",
            round(perf_counter() - start, 1),
            flush=True,
        )
    eligible = {k: values for k, values in curves.items() if len(values[1]) >= minimum}
    print("Factors with at least", minimum, "assignments:", len(eligible))
    print(
        "Counts by degree:",
        sorted(Counter(f.total_degree() for f, _ in eligible.values()).items()),
    )
    return eligible


class SplitRoot(Exception):
    """A square root has two distinct rational-function values on this curve."""


class CurvePlane(Plane):
    def __init__(self, factor, root=None):
        self.ring = fmpq_mpoly_ctx.get(("a", "b"), "lex")
        self.f = self.ring.from_dict(factor.to_dict())
        self.r = self.reduce(rad)
        self.root = root
        self.zero = (self.ring.constant(0), self.ring.constant(0))
        self.one = (self.ring.constant(1), self.ring.constant(0))

    def reduce(self, x):
        return self.ring.from_dict(x.to_dict()) % self.f

    def value(self, x):
        return tuple(self.reduce(t) for t in x)

    def mul(self, x, y):
        a, b = x
        c, d = y
        return ((a * c + self.r * b * d) % self.f, (a * d + b * c) % self.f)

    def vanishes(self, x):
        u, v = (s % self.f for s in x)
        if not v:
            return not u
        if self.root is not None:
            numerator, denominator = self.root
            return not (u * denominator + v * numerator) % self.f
        if (u * u - self.r * v * v) % self.f:
            return False
        raise SplitRoot(-u, v)

    def vector(self, p, q):
        # p and q have homogeneous coordinates. Clear both denominators in p-q.
        return tuple(
            sub(self.mul(x, q[2]), self.mul(y, p[2])) for x, y in zip(p[:2], q[:2])
        )

    def general(self, sites):
        for a, b, c in combinations(sites, 3):
            if self.vanishes(self.cross(self.vector(b, a), self.vector(c, a))):
                return False
        for a, b, c, d in combinations(sites, 4):
            u, v, w = [self.vector(pt, d) for pt in (a, b, c)]
            total = self.zero
            for x, y, z, weight in (
                (u, v, w, self.mul(b[2], c[2])),
                (v, w, u, self.mul(c[2], a[2])),
                (w, u, v, self.mul(a[2], b[2])),
            ):
                total = add(
                    total, self.mul(weight, self.mul(self.norm(x), self.cross(y, z)))
                )
            if self.vanishes(total):
                return False
        return True

    def placement(self, core, lengths, anchors, labels):
        origin = core[anchors[0]][:2]
        u, v = [difference(core[i][:2], origin) for i in anchors[1:3]]
        det = self.cross(u, v)
        den = add(det, det)
        assert not self.vanishes(den)
        r0, r1, r2, _ = [lengths[i] for i in labels]
        g = add(self.norm(u), sub(r0, r1))
        h = add(self.norm(v), sub(r0, r2))
        local = (
            sub(self.mul(g, v[1]), self.mul(h, u[1])),
            sub(self.mul(h, u[0]), self.mul(g, v[0])),
        )
        return tuple(add(n, self.mul(den, o)) for n, o in zip(local, origin)) + (den,)


class MetricCurvePlane(CurvePlane):
    def general(self, sites):
        pairs = list(combinations(range(len(sites)), 2))
        square = {(i, j): self.norm(self.vector(sites[i], sites[j])) for i, j in pairs}
        weights = [self.mul(pt[2], pt[2]) for pt in sites]
        for i, j, k in combinations(range(len(sites)), 3):
            x = self.mul(square[i, j], weights[k])
            y = self.mul(square[j, k], weights[i])
            z = self.mul(square[i, k], weights[j])
            t = sub(add(x, y), z)
            if self.vanishes(sub(tuple(4 * v for v in self.mul(x, y)), self.mul(t, t))):
                return False
        for i, j, k, l in combinations(range(len(sites)), 4):
            x = self.mul(square[i, j], square[k, l])
            y = self.mul(square[i, k], square[j, l])
            z = self.mul(square[i, l], square[j, k])
            t = sub(x, add(y, z))
            if self.vanishes(sub(self.mul(t, t), tuple(4 * v for v in self.mul(y, z)))):
                return False
        return True

    def placement(self, core, lengths, anchors, labels):
        # Use centers 0, 1 and 3. Subtract squared lengths in their oblique basis.
        a, b, _, origin = [core[i][:2] for i in anchors]
        ra, rb, _, r = [lengths[j] for j in labels]
        u, v = difference(a, origin), difference(b, origin)
        s, t = self.norm(u), self.norm(v)
        dot2 = sub(add(s, t), self.norm(difference(a, b)))
        den = sub(tuple(4 * x for x in self.mul(s, t)), self.mul(dot2, dot2))
        assert not self.vanishes(den)
        g, h = sub(add(s, r), ra), sub(add(t, r), rb)
        alpha = sub(tuple(2 * x for x in self.mul(t, g)), self.mul(dot2, h))
        beta = sub(tuple(2 * x for x in self.mul(s, h)), self.mul(dot2, g))
        return tuple(
            add(self.mul(den, o), add(self.mul(alpha, x), self.mul(beta, y)))
            for o, x, y in zip(origin, u, v)
        ) + (den,)


def score_curve(
    factor, rows, root=None, metric=False, five_sites=False, angle_only=False
):
    model = (MetricCurvePlane if metric else CurvePlane)(factor, root)
    if not model.r:
        return "zero radical", 0, 0
    lengths = [model.value(r) for r in squares]
    if any(model.vanishes(r) for r in lengths) or any(
        model.vanishes(sub(x, y)) for x, y in combinations(lengths, 2)
    ):
        return "coincident lengths", 0, 0
    core = [tuple(model.value(x) for x in pt) + (model.one,) for pt in points]
    if not model.general(core):
        return "core incidence", 0, 0
    sites = []
    for anchors, labels in rows:
        pt = model.placement(core, lengths, anchors, labels)
        den2 = model.mul(pt[2], pt[2])
        squared = [model.norm(model.vector(pt, p)) for p in core]
        if any(
            not model.vanishes(sub(squared[i], model.mul(den2, lengths[r])))
            for i, r in zip(anchors, labels)
        ):
            continue
        if not model.general(core + [pt]):
            continue
        if any(
            all(model.vanishes(s) for s in model.vector(pt, old)) for old, _ in sites
        ):
            continue
        hits = sum(
            any(model.vanishes(sub(d, model.mul(den2, r))) for r in lengths)
            for d in squared
        )
        assert hits >= 4
        sites.append((pt, hits))
    best = 0
    for size in range(1, min(5, len(sites)) + 1):
        for group in combinations(sites, size):
            if model.general(core + [p for p, _ in group]):
                best = max(best, sum(hits - 3 for _, hits in group))
    if angle_only and best >= 2:
        assert best == 2
        edges = [difference(core[(i + 1) % 5][:2], core[i][:2]) for i in range(5)]
        pairs = []
        for i, j in combinations(range(5), 2):
            if j - i in (1, 4):
                continue
            dot2 = sub(
                add(model.norm(edges[i]), model.norm(edges[j])),
                model.norm(difference(edges[i], edges[j])),
            )
            if model.vanishes(sub(dot2, lengths[0])):
                pairs.append((i, j))
        assert pairs, (factor, "no sixty-degree pair")
        print("Nonadjacent directed sides at sixty degrees:", pairs)
        return "sixty degrees", len(sites), best
    if five_sites and best >= 2:
        print(
            "Checking a full five-site set on",
            factor,
            "at upper score",
            best,
            flush=True,
        )
        assert best == 2
        witness = three_spoke_pool(model, core, lengths, metric)
        return ("17 matches" if witness else "below 17"), len(sites), best
    return "strict", len(sites), best


def analyze(minimum=4, metric=False, five_sites=False, angle_only=False):
    eligible = census(minimum, metric)
    outcomes = Counter()
    for name, (f, rows) in eligible.items():
        try:
            verdicts = [
                score_curve(
                    f, rows, metric=metric, five_sites=five_sites, angle_only=angle_only
                )
            ]
        except SplitRoot as fork:
            u, v = fork.args
            verdicts = [
                score_curve(f, rows, (s * u, v), metric, five_sites, angle_only)
                for s in (-1, 1)
            ]
        print(name, "assignments", len(rows), "branches", verdicts, flush=True)
        outcomes.update(verdicts)
    print("Generic curve cases:", sorted(outcomes.items()))
    if minimum >= 3:
        assert max(score for _, _, score in outcomes) < minimum
    if five_sites:
        assert all(kind != "17 matches" for kind, _, _ in outcomes)
    return outcomes


def three_spoke_pool(model, core, lengths, metric=False, target=17):
    sites = []
    for triple in combinations(range(5), 3):
        extra = next(i for i in range(5) if i not in triple)
        for labels in product(range(6), repeat=3):
            if metric:
                i, j, k = triple
                ri, rj, rk = labels
                pt = model.placement(core, lengths, (j, k, extra, i), (rj, rk, 0, ri))
            else:
                pt = model.placement(core, lengths, (*triple, extra), (*labels, 0))
            den2 = model.mul(pt[2], pt[2])
            d0 = model.norm(model.vector(pt, core[triple[0]]))
            if not model.vanishes(sub(d0, model.mul(den2, lengths[labels[0]]))):
                continue
            if not model.general(core + [pt]):
                continue
            if any(
                all(model.vanishes(x) for x in model.vector(pt, old))
                for old, _ in sites
            ):
                continue
            distances = [model.norm(model.vector(pt, p)) for p in core]
            row = tuple(
                next(
                    (
                        j
                        for j, r in enumerate(lengths)
                        if model.vanishes(sub(d, model.mul(den2, r)))
                    ),
                    -1,
                )
                for d in distances
            )
            assert all(row[i] == l for i, l in zip(triple, labels))
            sites.append((pt, row))
    print(
        "Distinct sites on the curve by matching counts:",
        sorted(Counter(5 - row.count(-1) for _, row in sites).items()),
    )
    sites.sort(key=lambda x: x[1].count(-1))
    for selected in combinations(sites, 5):
        total = sum(5 - row.count(-1) for _, row in selected)
        if total < target:
            continue
        if model.general(core + [pt for pt, _ in selected]):
            rows = [row for _, row in selected]
            print("Five jointly compatible sites with", total, "matches:", rows)
            return rows
    if target == 16:
        # A 4,4,3,3,2 arrangement can escape a three-circle search. Reflect a
        # core vertex across a line through two others to get two exact spokes.
        for selected in combinations(sites, 4):
            if sum(5 - row.count(-1) for _, row in selected) < 14:
                continue
            base = core + [pt for pt, _ in selected]
            if not model.general(base):
                continue
            for i, j in combinations(range(5), 2):
                for k in set(range(5)) - {i, j}:
                    origin, other, known = [core[t][:2] for t in (i, j, k)]
                    u, v = difference(other, origin), difference(known, origin)
                    den = model.norm(u)
                    dot2 = sub(
                        add(den, model.norm(v)), model.norm(difference(known, other))
                    )
                    pt = tuple(
                        add(model.mul(den, sub(add(o, o), w)), model.mul(dot2, z))
                        for o, w, z in zip(origin, known, u)
                    ) + (den,)
                    if not model.general(base + [pt]):
                        continue
                    den2 = model.mul(den, den)
                    d = [model.norm(model.vector(pt, p)) for p in core]
                    row = tuple(
                        next(
                            (
                                j
                                for j, r in enumerate(lengths)
                                if model.vanishes(sub(v, model.mul(den2, r)))
                            ),
                            -1,
                        )
                        for v in d
                    )
                    rows = [r for _, r in selected] + [row]
                    assert sum(5 - r.count(-1) for r in rows) >= 16
                    print(
                        "Four three-circle sites and a reflection attain 16:",
                        rows,
                        "reflection",
                        i,
                        j,
                        k,
                    )
                    return rows
    if target == 16:
        print(
            "No 16-match choice among the three-circle points and tested reflections."
        )
    else:
        print("No five generic sites with 17 matches on this curve.")
    return []


def family_test(target=17, metric=False):
    f = 3 * a * a * b * b - a * a + 8 * a * b - b * b + 3

    def run(root=None):
        model = (MetricCurvePlane if metric else CurvePlane)(f, root)
        core = [tuple(model.value(t) for t in pt) + (model.one,) for pt in points]
        lengths = [model.value(sq) for sq in squares]
        assert model.general(core)
        return three_spoke_pool(model, core, lengths, metric, target)

    try:
        return [run()]
    except SplitRoot as fork:
        u, v = fork.args
        return [run((s * u, v)) for s in (-1, 1)]


def held_out():
    from flint import fmpq_poly

    from seventeen import F, T, certify
    from seventeen import points as witness_points

    core, other = witness_points()
    rows = certify(core, other, lambda x: x % F)
    av, bv = fmpq_poly([1]), (13 * T * T - 3) / 4 - 2

    def ev(f):
        return sum((int(c) * av**i * bv**j for (i, j), c in f.terms()), fmpq_poly()) % F

    divisor = ev(cy - ey)
    g, inverse, _ = divisor.xgcd(F)
    assert g == 1
    root = ((ev(scale) * core[3][0] - ev(j * (cx + ex))) * inverse) % F
    assert (root * root - ev(rad)) % F == 0

    def ev_pair(t):
        return (ev(t[0]) + root * ev(t[1])) % F

    assert all(
        (ev_pair(t) - ev(scale) * c) % F == 0
        for point, known in zip(points, core)
        for t, c in zip(point, known)
    )
    anchors = (0, 1, 2, 4)
    confirmed = []
    for row in rows[:2]:
        labels = tuple(row[i] for i in anchors)
        assert all(not ev_pair(r) for r in equations(anchors, labels))
        confirmed.append(labels)
    bad = (*confirmed[0][:3], (confirmed[0][3] + 1) % 6)
    assert any(ev_pair(r) for r in equations(anchors, bad))
    print(
        "At the exact quartic example, both observed four-spoke points pass; a changed radius fails."
    )
    return anchors, confirmed, ev


def verify_five_sites():
    from flint import fmpq_poly

    from seventeen import F
    from seventeen import points as witness_points

    class QuarticField:
        def __init__(self):
            self.zero = (fmpq_poly(),)
            self.one = (fmpq_poly([1]),)

        def mul(self, x, y):
            return ((x[0] * y[0]) % F,)

        def vanishes(self, x):
            return not (x[0] % F)

    class Cartesian(QuarticField, CurvePlane):
        pass

    class Metric(QuarticField, MetricCurvePlane):
        pass

    original, _ = witness_points()
    for use_metric, model in ((False, Cartesian()), (True, Metric())):
        core = [((x,), (y,), model.one) for x, y in original]
        lengths = [
            model.norm(model.vector(core[i], core[j])) for i, j in [(0, 1), *DIAGONALS]
        ]
        assert model.general(core)
        witness = three_spoke_pool(model, core, lengths, use_metric)
        assert len(witness) == 5 and sum(5 - row.count(-1) for row in witness) == 17
    print(
        "Both unrestricted three-circle constructions recover 17 at the exact quartic control."
    )


def isolated_projection(anchors, labels):
    left, right = equations(anchors, labels)
    polys = [
        remove_collapsed_factors(e) for e in projection_equations(left, right) if e
    ]
    common = polys[0]
    for poly in polys[1:]:
        common = common.gcd(poly)
    residuals = [p // common for p in polys]
    projected = None
    for f, g in combinations(sorted(residuals, key=lambda e: e.total_degree()), 2):
        ans = f.resultant(g, "b")
        if ans:
            projected = ans if projected is None else projected.gcd(ans)
            if projected.total_degree() == 0:
                break
    assert projected is not None
    squarefree = ring.constant(1)
    for factor, _ in projected.factor()[1]:
        squarefree *= factor
    return common, squarefree


def projection_test():
    anchors, good, evaluate = held_out()
    for labels in (*good, (1, 2, 4, 5)):
        start = perf_counter()
        common, projected = isolated_projection(anchors, labels)
        if labels in good:
            # The observed point must appear on the recorded curve or in the
            # finite projection, including specializations of a leading coefficient.
            assert not evaluate(common) or not evaluate(projected)
        print(
            "Labels",
            labels,
            "curve degree",
            common.total_degree(),
            "squarefree projection degree",
            projected.total_degree(),
            "witness on common curve",
            not evaluate(common),
            "witness on finite projection",
            not evaluate(projected),
            "seconds",
            round(perf_counter() - start, 2),
        )


def replay():
    from seventeen import verify
    from sixteen import example

    start = perf_counter()
    pilot()
    held_out()
    first = analyze(3)
    second = analyze(3, metric=True)
    assert {k: v for k, v in first.items() if k[0] == "strict"} == {
        k: v for k, v in second.items() if k[0] == "strict"
    }
    complete = analyze(2, five_sites=True)
    angle = analyze(2, metric=True, angle_only=True)
    assert complete["below 17", 3, 2] == angle["sixty degrees", 3, 2] == 5
    assert all(not rows for rows in family_test(17, metric=True))
    verify_five_sites()
    verify()
    example()
    print(
        "PASS. Finite exception theorem, both exact examples, and the moving-family checks,",
        round(perf_counter() - start, 1),
        "seconds.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled to check the proof.")
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--census", action="store_true")
    parser.add_argument(
        "--curves",
        action="store_true",
        help="also check each candidate curve generically",
    )
    parser.add_argument(
        "--metric",
        action="store_true",
        help="use a Gram determinant and only distances for incidence",
    )
    parser.add_argument("--minimum", type=int, default=4, choices=(1, 2, 3, 4))
    parser.add_argument(
        "--family",
        action="store_true",
        help="test three matching spokes on a variable-angle curve",
    )
    parser.add_argument("--family-target", type=int, choices=(16, 17), default=17)
    parser.add_argument(
        "--projection",
        action="store_true",
        help="test isolated parameters and a quartic control",
    )
    parser.add_argument(
        "--seventeen",
        action="store_true",
        help="test full five-site sets on all eligible curves",
    )
    parser.add_argument(
        "--control",
        action="store_true",
        help="recover five extra sites from the quartic witness pentagon alone",
    )
    parser.add_argument(
        "--angle-audit",
        action="store_true",
        help="prove all moving score-two cases have a sixty-degree pair",
    )
    parser.add_argument(
        "--replay",
        action="store_true",
        help="rebuild the full finite-exception calculation and both examples",
    )
    args = parser.parse_args()
    if args.replay:
        replay()
    elif args.angle_audit:
        analyze(2, args.metric, angle_only=True)
    elif args.control:
        verify_five_sites()
    elif args.seventeen:
        analyze(2, args.metric, True)
    elif args.projection:
        projection_test()
    elif args.family:
        family_test(args.family_target, args.metric)
    elif args.curves:
        analyze(args.minimum, args.metric)
    elif args.census:
        census(args.minimum, args.metric)
    else:
        pilot()
