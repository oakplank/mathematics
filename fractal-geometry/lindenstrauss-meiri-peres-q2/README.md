# What happens when you add many random points on a circle?

Draw $n$ independent points from the same distribution on a circle. Add them and wrap the sum back onto the circle. Lindenstrauss, Meiri and Peres asked whether, as $n$ grows, every set carrying positive probability must eventually have dimension close to one. [Original question, p. 900](https://arxiv.org/pdf/math/9905213#page=30)

Fix an integer $p\ge2$. The distribution must stay the same when every point is multiplied by $p$ modulo one. It must also be ergodic, meaning that every invariant event has probability zero or one. Positive entropy means that reading successive base-$p$ digits produces a positive amount of new information per digit on average.

**The answer is yes.** Pick a dimension below one, say $0.99$. Once enough independent points have been added, every Borel set that carries any positive probability has Hausdorff dimension at least $0.99$. The number of points needed can depend on the original distribution.

## Why the average can hide part of the answer

Take $p=2$. Flip a coin to choose either the odd or the even digit positions. Fill those positions with independent fair bits and put zeros in the others. Doubling shifts the digits and swaps the two choices. Shifting twice on either choice gives independent fair bits again. This makes the input ergodic.

Now add two independent samples. Half the time their chosen positions are opposite. The sum then has independent fair bits in every position and is uniform. The other half of the time their positions line up. In the phase with the random bit last in each two-bit block, the sum in each block is $0$, $1$, or $2$ with probabilities $1/4$, $1/2$, and $1/4$. This gives $1.5$ bits of entropy per two digits. The shifted phase has the same rate.

The two components have dimensions $1$ and $3/4$. Their average is $7/8$, but the **lower dimension** is $3/4$. Even a much rarer component would still count. The proof shows that a single cutoff works for all the components at once.

Jacob Branch directed the project. OpenAI Codex developed and checked the argument. The full theorem has a written proof. The partial Lean supplement checks a compactness lemma and a digit-carry bound. The GitHub preprint has not undergone journal peer review. [Paper](https://github.com/oakplank/lindenstrauss-meiri-peres-question-2/blob/main/paper.pdf) · [Lean source and replay instructions](https://github.com/oakplank/lindenstrauss-meiri-peres-question-2#scope-of-the-lean-supplement)
