# Which multipliers spread points evenly around a circle?

Think of a point on a circular track. Multiplying its position by an integer makes it go around the track and keeps the final position. For example, three times a quarter-turn lands at three quarters of a turn. Start with a random point whose distribution stays the same under doubling. Assume that no single position has positive probability.

Pick one of the first $N$ multipliers with equal probability and apply it to the point. As $N$ grows, does the result approach the uniform distribution, where an arc gets probability equal to its share of the track?

| Multipliers at base two | What happens to the averaged distribution |
| --- | --- |
| $1,3,7,15,31,\ldots$ | It approaches uniform exactly when the starting distribution was uniform. |
| $1,4,9,18,35,\ldots$ | It approaches uniform for every starting distribution described above. |
| $1,3,9,27,81,\ldots$ | Whether convergence holds for a typical input remains open. |

The first two rows can be mixed. At index $n$, counting from zero, choose either $2^{n+1}-1$ or $2^{n+1}+n-1$. If you choose the first row only at square indices, about $\sqrt N$ of the first $N$ choices change. Their share tends to zero, so every allowed input still approaches uniform. If you choose the first row at every even index, its share tends to one half. Now every neighborhood of invariant distributions contains a smaller open neighborhood where convergence fails for every input. The paper proves this distinction for every integer base $p\ge2$ and every choice of indices. [Near-power theorem and proof](https://github.com/oakplank/haar-convergence-multiplier-sequences/blob/main/paper.pdf#page=3)

## What the classification says

A multiplier sequence counts as successful if a typical input both has no point masses and gives uniform averages. Here “typical” has a topological meaning. In the full space of invariant distributions, the successful inputs must contain an intersection of countably many dense open sets. This criterion puts no probability distribution on the choice of input.

Every finite list of increasing multipliers can start a successful sequence. Just continue with consecutive positive integers. A typical *sequence* fails. After any finite list, one can append a much longer block of powers of the base. Each of those powers reproduces the starting distribution. A typical sequence has prefixes dominated by such powers at arbitrarily large lengths.

The mathematical label for the exact complexity is **$\boldsymbol{\Pi}^0_3$-complete**. One reason it appears here is that any pattern of marked indices can be encoded into a multiplier sequence. The sequence succeeds exactly when the marked share tends to zero. Ki and Linton had already determined the complexity of this density-zero test. [Ki–Linton (1994)](https://doi.org/10.4064/fm-144-2-163-179)

Jacob Branch directed the project. OpenAI Codex developed and checked the arguments. The classification and the theorem for the two nearby choices have written proofs. Lean verifies the first row of the table and its consequence for the universal question. The first row also follows from Huang's earlier theorem, and Lesigne's theorem gives the second row. Priority for the classification is unverified. [Preprint and verification](https://github.com/oakplank/haar-convergence-multiplier-sequences) · [Huang, Theorem 4.1](https://arxiv.org/pdf/1606.06078v2#page=6) · [Lesigne, Theorem 4](https://doi.org/10.1017/S014338570000571X)
