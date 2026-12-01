# Positive length of products of self-similar sets

Pick a number from each of finitely many non-singleton self-similar sets on the real line and multiply the numbers. This preprint gives a proof that the resulting set has positive Lebesgue measure whenever the input Hausdorff dimensions sum to more than one. The hypothesis allows overlaps. It also allows three factors whose dimensions sum to more than one even when every pair falls below one. [Banaji and Yu, Conjecture 4.5](https://arxiv.org/html/2503.07508v3#S4.Thmthm5)

[Paper (PDF)](positive-length-products.pdf) · [Typesetting source](positive-length-products.typ)

The proof first treats independent digits at equal contraction ratios within each input system. A subsystem argument transfers the set conclusion to arbitrary real self-similar sets. Later sections give the stronger measure statement for homogeneous systems satisfying the open set condition and a criterion for analytic functions.

Run [the product checks](check_products.py) and [the curvature checks](check_curvature.py) using Python 3.10 or later. They test finite prefix identities, projected pair coincidences, and concrete examples from the proof. The infinite-scale conclusions use the written argument. Rebuild the PDF with `typst compile positive-length-products.typ`.

Jacob Branch directed the research. OpenAI Codex developed the proofs and code. Separate Codex sessions reviewed the arguments. This research preprint awaits independent human review.
