# How a Cantor shadow can have zero length

Form one set from the real numbers with only 0s and 1s after the radix point in base 3. Form a second set the same way in base 4. Put the first number on the horizontal axis and the second on the vertical axis. All possible pairs make a planar set of dimension about 1.131.

A projection records one coordinate along a line. Up to a constant scale, it sends a pair $(x,y)$ to $x+\lambda y$. Hochman asked whether every direction away from the two axes must give a shadow of positive length. The paper constructs a dense set of positive slopes where the whole shadow has length zero. That means such a slope occurs in every open interval of positive slopes. [Original question, Problem 4.10](https://math.huji.ac.il/~mhochman/preprints/icm-4.pdf#page=19)

The two digit systems occasionally line up extremely closely at a chosen slope. When that happens, a magnified version of the shadow misses the same interval modulo one. The construction makes this happen at arbitrarily large magnifications. A set of positive length could not keep missing that interval at those scales. The conclusion concerns the projection of the whole set.

The standalone preprint explains the argument and distinguishes these exceptional slopes from the separate question about any preassigned slope. Its Lean project also checks the dimension and the geometric projection. [Current paper and proof](https://github.com/oakplank/zero-length-cantor-projections) · [Original catalogue entry](README.md)
