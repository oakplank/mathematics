# How the six rare pairs can meet in a ten-point crescent

Jacob Branch (@oakplank) · Research preprint · 30 November 2026

A ten-point planar **crescent** is a set of ten distinct points in the Euclidean plane. No three lie on a line and no four lie on a circle. Its 45 unordered pairs have nine distances, occurring exactly 1, 2, …, 9 times. Call a pair **rare** if its distance occurs once, twice or three times in the whole set. There are six rare pairs. Join the points of each rare pair by an edge.

**Theorem.** Up to relabeling the ten points, the rare edges must form one of the following two graphs.

1. A path on four vertices and three disjoint edges.
2. A triangle, three disjoint edges and one isolated vertex.

There are 66 simple ways for six edges to join ten unnamed vertices before the plane constraints. Only these two can occur in a solution. In both, deleting a vertex that belongs to two rare edges leaves nine points with exactly four disjoint rare edges. The other 32 pairs use all six common distances. Deleting one more endpoint of a rare edge leaves eight points with exactly three disjoint rare pairs. Their other 25 pairs also use all six common distances. Realizability of either graph remains open.

## A short proof from the eight-point theorem

The independently completed eight-point theorem says that any six lengths cover at most 25 of the 28 pairs on any eight vertices. Apply it to the six most frequent lengths of the entire set. This shows that deleting any two vertices leaves at least three of the six rare pairs. Thus **any two vertices can meet at most three rare pairs between them**. [Eight-point theorem and computation](eight-point-extensions/proof.md)

If a vertex met four rare pairs, deleting it and any other vertex would violate that rule. If a vertex met three, choose a second vertex on one of the three rare edges that miss the first vertex. Again the two vertices would meet at least four pairs. Thus each vertex meets at most two rare pairs. Two such degree-two vertices must be adjacent, since otherwise their four rare pairs would all be different. The degree count below then gives the two stated graphs.

Lean 4.33.1 verifies the incidence step from the eight-point bound. It derives the degree bound, adjacency of the degree-two vertices, the two profiles for the numbers of degree-two and isolated vertices, and the four disjoint pairs left after deleting a degree-two vertex. Its inputs are six edges with two endpoints each, on ten named points, and the bound on pairs touched by two vertices. The geometric input is established by the separate exact computations. [Lean source](RarePairDegrees.lean)

## The two graphs

Let $n_i$ be the number of vertices with rare degree $i$. As just proved, every degree is at most two. Counting vertices and edge ends gives $n_2-n_0=2$. There are at least two degree-two vertices. They are pairwise adjacent by the two-vertex bound above. Maximum degree two then allows at most three of them. With two, they form the interior of a four-vertex path and the other six vertices pair off. With three, they form a triangle, six other vertices pair off and one is isolated. Removing any degree-two vertex in either graph gives the asserted four disjoint rare pairs. All six common distances remain, since removing one point deletes at most three pairs of any fixed length and each common distance occurs at least four times. For the subsequent eight-point set, if the 25 common pairs used only five lengths, adjoining a rare length would give six lengths covering at least 26 pairs. The eight-point theorem forbids this.

Both graphs have independence number five. This means five points can be chosen with no rare pair, and every six points contain a rare pair. The finite check constructs all connected graph types through six edges by adding a pendant vertex or a missing edge. Taking their disjoint unions and padding with isolated vertices gives 66 types on ten vertices. Seventeen have maximum degree at most two, and precisely the two above have all degree-two vertices adjacent. [Graph check](eight-point-patterns/rare_graphs.py)

## Reproducing the geometric input

The eight-point bound uses the following four calculations in order.

1. [Seven points with at most five distances](five-distance-cores/proof.md).
2. [Seven points with six distances](six-distance-cores/proof.md).
3. [Four unrestricted additions to Wang’s finite six-point family](finite-six-point-cores/proof.md).
4. [All eight-point exceptions to the 25-pair bound](eight-point-extensions/proof.md).

The first three stages authenticate the input classifications. The last stage rebuilds the marked patterns with two enumerators, tests their real realizations, and counts the two possible graphs. The full run requires Python 3.13, a C++ compiler named `g++` and access to the pinned tables on GitHub. From this directory run

```sh
uv run --no-project --isolated --python 3.13 --with python-flint==0.9.0 --with sympy==1.14.0 python -B -u replay.py
```

Use `--stage` with a linked directory name to run one stage. The Lean file checks the graph incidence implications with Lean 4.33.1 and mathlib. [Release checks](verification.md)

Yifei Wang classified the six-point patterns in the proof for nine points. Vishaal Surya published the exact reproduction tables used here. Jacob Branch directed the ten-point investigation. OpenAI Codex derived the reductions and wrote the verification programs. Independent human review is pending. [Wang](https://arxiv.org/abs/2611.03688) · [Surya’s pinned tables](https://github.com/Vishaal-Surya/erdos-217-n9-verification/tree/78fb7870802c6da5f182b194dbba3dbeab2bcc8e)
