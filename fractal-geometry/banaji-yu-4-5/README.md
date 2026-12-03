# What happens when you multiply Cantor sets?

Choose one point from each of several self-similar sets on the line. Keep every number you can obtain by multiplying the chosen points. Banaji and Yu asked when this set of products has positive length. The paper proves that the sum of the input Hausdorff dimensions exceeding one suffices. Hausdorff dimension measures how the number of pieces needed to cover a set grows as the pieces get smaller. [Original conjecture](https://arxiv.org/html/2503.07508v3#S4.Thmthm5)

Take numbers of the form $1+\sum_{j\ge1}e_j5^{-j}$ with every $e_j$ either 0 or 1. This set has dimension $\log 2/\log 5$, about 0.431. Every pair of copies has total dimension about 0.861. Three copies have total dimension about 1.292, so their product has positive length. Summing the same three sets gives a different outcome. At each digit there are only four possible totals, 0 through 3, in base 5. The three-fold sum has zero length.

The theorem permits overlapping copies, reflections, and different contraction ratios. Positive length means that the set of products has positive Lebesgue measure. Whether a particular product contains an interval is a finer question. The standalone preprint includes the full Lean proof of the set theorem. [Current paper, source, and proof](https://github.com/oakplank/banaji-yu-product-sets)

The [earlier manuscript](positive-length-products.pdf), [typesetting source](positive-length-products.typ), and finite [product](check_products.py) and [curvature](check_curvature.py) checks remain available in this catalogue.
