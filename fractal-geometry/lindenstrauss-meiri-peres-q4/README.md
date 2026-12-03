# Adding thin sets on a circle

Think of the circle as a clock with circumference one. Adding two points means adding their positions and wrapping around. An input set is invariant in base $p$ if multiplying all its points by $p$ and wrapping around gives back exactly the same set.

Lindenstrauss, Meiri and Peres gave a test for a list of prescribed dimensions $0<d_i<1$. When $\sum_i d_i/|\log d_i|$ diverges, the dimensions of the successive sums approach one for every choice of invariant sets with those dimensions. They could also construct sums that stay below one when the series is sufficiently small. Question 4 asks about every finite value of the series. [Original question and Example 10.3, p. 900](https://arxiv.org/pdf/math/9905213#page=30)

The answer is yes. The construction gives each input exactly its prescribed dimension. One gap below dimension one then works for every finite sum. Even if the first set has dimension very close to one, the later additions cannot erase that gap. The paper shows how to line up gaps in the digits of the early sets and keep the later digits sparse at the positions that matter, including the effect of carrying.

The four-page preprint includes an example outside the original smallness regime. Lean verifies the uniform gap and the limiting statement on the circle. [Paper, source, and Lean proof](https://github.com/oakplank/lindenstrauss-meiri-peres-question-4)
