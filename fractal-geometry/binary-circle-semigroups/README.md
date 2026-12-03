# How can a set miss one third and still have dimension one?

Write each point on the circle as a binary fraction between zero and one. If a point has two expansions, use the one ending in zeros. To add two points, add the fractions and keep the fractional part. An exact sum of one wraps to zero. Adding any two points of the set in this paper gives another point in the set. Turning any of a point’s binary ones into zeros also gives a point in the set. The number `1/3` lies outside it. [Paper and proof](https://github.com/oakplank/binary-circle-semigroups)

## Where the missing point comes from

One third is `.010101…` in binary. It never has two zeros in a row. Every number in the construction has arbitrarily long runs of zeros. The hard part is keeping some of those zeros after addition, because addition can carry a one into an earlier digit.

The construction puts a bound on how long you wait for a zero run of any given length. To get three zeros in both inputs at the same place, first find a long zero run in one input. It lasts long enough for three zeros in the other input to fit inside it. At that position each remaining binary fraction is at most one eighth. Even together they stay below one half, so the sum has a zero there. Longer common runs protect more digits. [Paper, §2](https://github.com/oakplank/binary-circle-semigroups/blob/main/paper.pdf)

## Where the dimension comes from

Put down a block of free bits, then some zeros, then another free block. The first eight gaps have lengths **1, 2, 1, 3, 1, 2, 1, 4**. Long gaps occur, but the average cost is at most two padding digits per block. With blocks of length 100, this already gives dimension at least `100/102`. The union contains examples for every block length, so its dimension reaches one. [Paper, §3](https://github.com/oakplank/binary-circle-semigroups/blob/main/paper.pdf)

## Why the wording changes the answer

Han Yu's February 2018 arXiv version asks about proper sum-stable unions of closed doubling-invariant sets. A counterexample was already implicit in a 1999 paper by Lindenstrauss, Meiri and Peres, using Furstenberg's work. Their finite sums have zero length and their dimensions tend to one. The new note explains that deduction, gives the explicit zero-run family, and also shows how to start from a spacing shift constructed by Kwietniak. [Yu v1, §7](https://arxiv.org/pdf/1802.04137v1#page=8) · [1999 paper, p. 877](https://arxiv.org/pdf/math/9905213#page=7) · [Kwietniak, Theorem 25](https://arxiv.org/pdf/1111.0190#page=14)

In the April 2018 arXiv version, one digit is free. For every positive point, its piece can put a zero **or a one** in front of the whole expansion. After eight steps that gives a point in each of 256 equal arcs. As the number of steps grows, every closed piece with a positive point must fill the circle. For a concrete check, `3/4 = .11000…` has only two ones. Adding a leading one gives `7/8 = .11100…`. Now the first three one positions form an arithmetic progression. This breaks the proposed rule for that particular progression-free piece. The journal edition's digit indices remain unverified. [Yu v2, pp. 4–7](https://arxiv.org/pdf/1802.04137v2#page=4)

Jacob Branch directed the project. OpenAI Codex developed the argument, wrote the Lean proofs and prepared the exposition. [Formal statements and replay](https://github.com/oakplank/binary-circle-semigroups#what-lean-checks)
