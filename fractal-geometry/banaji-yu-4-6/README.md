# Absolute continuity of products of self-similar measures

When independent positive random numbers come from self-similar distributions, when does their product have a density? This preprint gives a proposed proof for every finite number of factors when their lower correlation dimensions sum to more than one. It covers unequal contraction ratios, exact overlaps, and reflections. The proof also gives the conclusion under the weaker assumption that the sum of the lower information dimensions exceeds one. [Banaji and Yu, Conjecture 4.6](https://arxiv.org/html/2503.07508v3#S4.Thmthm6)

[Paper (PDF)](products-of-measures.pdf) · [Typesetting source](products-of-measures.typ) · [Examples and checks](check_examples.py)

The paper gives the positive-contraction argument and the orientation argument in the same document. Key inputs are the random dimension theorem of Solomyak and Śpiewak and the projection theorem of Algom and Shmerkin. A separate Codex session reviewed the conditional estimates and the return from stationary times to the original measures. This is an analytic candidate proof awaiting independent human review. [Random dimension input](https://arxiv.org/abs/2301.10620) · [Projection input](https://arxiv.org/abs/2407.16262)

Run `python check_examples.py` with Python 3.10 or later for finite examples, including signed compositions and an overlapping presentation. Rebuild the PDF with `typst compile products-of-measures.typ`.

Jacob Branch directed the research. OpenAI Codex developed the proof and computations.
