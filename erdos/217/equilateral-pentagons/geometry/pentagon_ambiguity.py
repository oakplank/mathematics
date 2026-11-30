"""Exact checks for the five-cycle example. Run with ordinary Python 3."""

from collections import Counter, defaultdict
from itertools import combinations, permutations, product


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def shift(point, vector):
    return tuple(add(x, y) for x, y in zip(point, vector))


def difference(point, origin):
    return tuple(sub(x, y) for x, y in zip(point, origin))


class Plane:
    """Cartesian coordinates with integer coefficients on products of radicals."""

    def __init__(self, *radicands):
        self.products = [1]
        for radicand in radicands:
            self.products += [p * radicand for p in self.products]
        self.zero = (0,) * len(self.products)
        self.origin = (self.zero, self.zero)

    def integer(self, value):
        return (value,) + self.zero[1:]

    def mul(self, x, y):
        coefficients = list(self.zero)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                coefficients[i ^ j] += a * b * self.products[i & j]
        return tuple(coefficients)

    def norm(self, point):
        x, y = point
        return add(self.mul(x, x), self.mul(y, y))

    def cross(self, u, v):
        return sub(self.mul(u[0], v[1]), self.mul(u[1], v[0]))

    def inspect(self, points):
        """Return all distance and triangle signatures after checking general position."""
        assert len(set(points)) == 5
        distances = {(i, j): self.norm(difference(points[i], points[j]))
                     for i, j in combinations(range(5), 2)}
        assert sorted(Counter(distances.values()).values()) == [1, 1, 1, 1, 1, 5]
        triangles = {}
        for triple in combinations(range(5), 3):
            a, b, c = (points[i] for i in triple)
            assert self.cross(difference(b, a), difference(c, a)) != self.zero
            triangles[triple] = tuple(sorted(distances[pair] for pair in combinations(triple, 2)))
        for a, b, c, d in combinations(points, 4):
            u, v, w = (difference(point, d) for point in (a, b, c))
            terms = [self.mul(self.norm(u), self.cross(v, w)),
                     self.mul(self.norm(v), self.cross(w, u)),
                     self.mul(self.norm(w), self.cross(u, v))]
            assert add(add(terms[0], terms[1]), terms[2]) != self.zero
        return tuple(sorted(distances.values())), triangles


def cycle(plane, edges):
    point = plane.origin
    vertices = []
    for edge in edges:
        vertices.append(point)
        point = shift(point, edge)
    assert point == plane.origin
    return vertices


def check_orders(plane, edges, unit_square):
    assert all(plane.norm(edge) == unit_square for edge in edges)
    pairs = [plane.norm(shift(u, v)) for u, v in combinations(edges, 2)]
    assert len(set(pairs)) == 10 and unit_square not in pairs
    assert plane.zero not in pairs and tuple(4 * a for a in unit_square) not in pairs
    signatures = Counter()
    observations = defaultdict(set)
    swap_checks = 0
    for order in permutations(edges):
        points = cycle(plane, order)
        signature, triangles = plane.inspect(points)
        signatures[signature] += 1
        assert len(set(triangles.values())) == 10
        for fixed, sides in triangles.items():
            observations[sides].add(signature)
            if sides.count(unit_square) != 1:
                continue
            missing = sorted(set(range(5)).difference(fixed))
            completions = set()
            for choices in product((False, True), repeat=2):
                placed = list(points)
                for i, reflect in zip(missing, choices):
                    if reflect:
                        neighbor_sum = shift(points[(i - 1) % 5], points[(i + 1) % 5])
                        placed[i] = difference(neighbor_sum, points[i])
                assert all(placed[i] == points[i] for i in fixed)
                new_signature, new_triangles = plane.inspect(placed)
                assert new_triangles[fixed] == sides
                completions.add(new_signature)
            assert len(completions) == 4
            swap_checks += 1
    assert len(signatures) == 12 and set(signatures.values()) == {10}
    assert Counter((sides.count(unit_square), len(shapes))
                   for sides, shapes in observations.items()) == {(1, 4): 15, (2, 6): 10}
    assert swap_checks == 600
    return len(signatures), swap_checks


def right_triangle_cases(plane):
    # Coordinates scaled by 26, in the basis 1, sqrt(7), sqrt(39), sqrt(273).
    def point(x, y):
        return (plane.integer(26 * x), plane.integer(26 * y))

    a, b, c = point(0, 0), point(2, 0), point(0, 3)
    for e, f in product((1, -1), repeat=2):
        d = ((26, 0, 3 * e, 0), (39, 0, 2 * e, 0))
        h = ((0, 13 * f, 0, 0), (39, 0, 0, 0))
        yield e, f, [a, b, d, c, h]


def right_triangle():
    plane = Plane(7, 39)
    moments = set()
    base = None
    for e, f, points in right_triangle_cases(plane):
        signature, triangles = plane.inspect(points)
        fixed = tuple(plane.integer(26**2 * side) for side in (4, 9, 13))
        assert triangles[0, 1, 3] == fixed
        moment = tuple(map(sum, zip(*signature)))
        assert moment == (38870, -2028 * f, 468 * e, -78 * e * f)
        moments.add(moment)
        if (e, f) == (1, -1):
            base = points
    assert len(moments) == 4
    edges = [difference(base[(i + 1) % 5], base[i]) for i in range(5)]
    print("Right triangle with squared sides 4, 9, 13: four distinct exact sums of squared distances.")
    print("Numerators over 676, on 1, sqrt(7), sqrt(39), sqrt(273):", sorted(moments))
    return check_orders(plane, edges, plane.integer(26**2 * 4))


def second_example():
    # Coordinates scaled by 17, in 1, sqrt(51). Observed sides squared 100, 340, 360.
    plane = Plane(51)
    edges = [((170, 0), (0, 0)), ((-34, 9), (153, 2)), ((-34, -9), (153, -2)),
             ((-102, 0), (-136, 0)), ((0, 0), (-170, 0))]
    _, triangles = plane.inspect(cycle(plane, edges))
    assert triangles[0, 1, 3] == tuple(plane.integer(17**2 * x) for x in (100, 340, 360))
    return check_orders(plane, edges, plane.integer(17**2 * 100))


def draw_figure():
    from math import sqrt
    from pathlib import Path
    import matplotlib.pyplot as plt

    plane = Plane(7, 39)
    def value(coefficients):
        return sum(a * sqrt(d) for a, d in zip(coefficients, plane.products))

    fig, axes = plt.subplots(2, 2, figsize=(7.4, 6.8))
    fig.subplots_adjust(left=.06, right=.97, bottom=.09, top=.81, hspace=.24, wspace=.16)
    fig.text(.07, .946, "One triangle, four different point sets", fontsize=20, weight="bold")
    fig.text(.07, .891, "The three dark points stay fixed. Each blue outline has five edges of length 2.",
             fontsize=10.2, color="#354553")
    fig.text(.07, .853, "The dashed lines complete the right triangle with legs 2 and 3.",
             fontsize=10.2, color="#354553")
    for ax, (_, _, points) in zip(axes.flat, right_triangle_cases(plane)):
        xy = [tuple(value(t) / 26 for t in p) for p in points]
        def line(indices, **kwargs):
            ax.plot(*zip(*(xy[i] for i in indices)), **kwargs)
        line([0, 3, 1], color="#6d777e", linestyle=(0, (3, 3)), linewidth=1.4)
        line([0, 1, 2, 3, 4, 0], color="#26788b", linewidth=2.0)
        line([0, 1, 3], marker="o", linestyle="none", color="#172e3d", markersize=6)
        line([2, 4], marker="o", linestyle="none", color="#ca582c", markersize=7,
             markeredgecolor="white", markeredgewidth=.8)
        signature, _ = plane.inspect(points)
        total = sum(value(s) for s in signature) / 26**2
        ax.set_title(f"Total {total:.2f}", fontsize=12, loc="center", color="#22323e", pad=2)
        ax.set(xlim=(-1.6, 2.35), ylim=(-.26, 3.25), aspect="equal")
        ax.axis("off")
    fig.text(.07, .037, "The total adds all ten squared distances. A turn, reflection or relabeling preserves it.",
             fontsize=10, color="#354553")
    output = Path(__file__).with_name("pentagon-ambiguity.png")
    fig.savefig(output, dpi=175, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", action="store_true", help="also draw the figure with matplotlib")
    args = parser.parse_args()
    for label, verify in (("Right triangle", right_triangle), ("Second triangle", second_example)):
        shape_count, fixed_tests = verify()
        print(f"{label}: 120 orders, {shape_count} distance multisets, {fixed_tests} four-completion tests.")
        print("Of the 25 triangle types, 15 belong to four sets and 10 belong to six in the finite collection.")
    if args.figure:
        draw_figure()
