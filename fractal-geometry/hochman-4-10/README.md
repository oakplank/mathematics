# Zero-length projections of independent Cantor sets

The middle-thirds Cantor set plus a scaled middle-fourths Cantor set has zero Lebesgue length for a dense set of positive scales. This set of scales is a countable intersection of open sets. Peres and Shmerkin's theorem gives Hausdorff dimension one at every positive scale. The unscaled case remains open here.

[Paper (PDF)](cantor-projections.pdf) · [Typesetting source](cantor-projections.typ) · [Lean proof](MissingInterval.lean)

## How this answers Hochman's question

Consider numbers with digits 0 or 1 in base 3, and the analogous set in base 4. Each set is compact. Multiplication by its base modulo one drops the first digit and maps it onto itself. The dimension of their product is $\log_3 2+\log_4 2>1$. Projection in the direction $(1,\lambda)$ differs from the sum $x+\lambda y$ by an isometry and a nonzero scale factor. Consequently a zero-length sum at a positive scale gives a non-axis projection of zero length. [Hochman, Problem 4.10, p. 19](https://math.huji.ac.il/~mhochman/preprints/icm-4.pdf#page=19) · [Peres and Shmerkin, Theorem 2](https://arxiv.org/abs/0705.2628)

## Reproduce the formal check

With Lean installed through elan, set `proof` to the absolute path of the downloaded file.

```sh
proof=/absolute/path/to/MissingInterval.lean
git clone https://github.com/leanprover-community/mathlib4.git
cd mathlib4
git checkout 0df444a360eaa60ab8c11dca51a86af692955474
lake exe cache get
lake env lean "$proof"
```

The pinned version uses Lean 4.33.1. The last theorem, `CantorSums.denseGdelta_null_centralSum`, asserts density and the Gδ property for the full set of positive scales with zero Lebesgue measure. The file prints the axioms of twelve declarations. All use only `propext`, `Classical.choice`, and `Quot.sound`. The dimension comparison and interpretation as an answer to Hochman are in the paper. To rebuild the PDF, run `typst compile cantor-projections.typ`.

Jacob Branch directed the investigation. OpenAI Codex developed the proof, formalization, and checks. This is a public preprint awaiting independent human review.
