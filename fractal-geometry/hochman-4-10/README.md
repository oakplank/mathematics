# Zero-length projections of independent Cantor sets

The paper and its full Lean proof now have a [standalone repository](https://github.com/oakplank/zero-length-cantor-projections). This directory preserves the original publication.

The middle-thirds Cantor set plus a scaled middle-fourths Cantor set has zero Lebesgue length for a dense set of positive scales. This set of scales is a countable intersection of open sets. Peres and Shmerkin's theorem gives Hausdorff dimension one at every positive scale. The unscaled case remains open here.

[Paper (PDF)](cantor-projections.pdf) · [End-to-end Lean theorem](ProductDimension.lean) · [Orthogonal projection proof](HochmanAudit.lean) · [Cantor sum proof](MissingInterval.lean) · [Typesetting source](cantor-projections.typ)

## How this answers Hochman's question

Consider numbers with digits 0 or 1 in base 3, and the analogous set in base 4. Each set is compact. Multiplication by its base modulo one drops the first digit and maps it onto itself. The dimension of their product is $\log_3 2+\log_4 2>1$. Projection in the direction $(1,\lambda)$ differs from the sum $x+\lambda y$ by an isometry and a nonzero scale factor. Consequently a zero-length sum at a positive scale gives a non-axis projection of zero length. [Hochman, Problem 4.10, p. 19](https://math.huji.ac.il/~mhochman/preprints/icm-4.pdf#page=19) · [Peres and Shmerkin, Theorem 2](https://arxiv.org/abs/0705.2628)

## What Lean verifies

The theorem `HochmanAudit.counterexample` combines all the hypotheses and the failure of the proposed conclusion. The plane is ℂ with its real Euclidean inner product. A point belongs to the product precisely when its real part belongs to the base-3 digit set and its imaginary part belongs to the base-4 digit set. [The theorem and dimension proof](ProductDimension.lean) · [Definitions and geometric proof](HochmanAudit.lean)

- The ratio of the logarithms is irrational. Each digit set is closed in ℝ, lies in [0,1], and maps **onto itself** under multiplication by its base modulo one. Their maxima are 1/2 and 1/3, respectively.
- The product has Hausdorff dimension **at least 9/8**, which suffices for Problem 4.10. The proof sends blocks of nine binary digits to five ternary digits and four quaternary digits. The inverse coding onto the unit interval is Hölder with exponent 9/8. The exact value $\log_3 2+1/2$ in the paper also follows from the usual separated-cylinder dimension calculation.
- For some slope strictly between 1 and 2, the **entire orthogonal image** of the Cartesian product has one-dimensional Hausdorff measure zero, the ordinary length measure on the line. Lean uses mathlib's orthogonal projection onto the **real** span of $(1,s)$. The theorem `HochmanAudit.denseGdelta_null_projection` also checks that all positive slopes with this property form a dense $G_\delta$.

## Reproduce the formal check

Install Lean through elan and have Python 3 available. From a directory containing neither checkout, run the following commands in a POSIX shell. The Python checker builds all three source files in a new temporary directory and prints the axiom reports.

```sh
git clone https://github.com/oakplank/mathematics.git
proof_dir="$(pwd)/mathematics/fractal-geometry/hochman-4-10"
git clone https://github.com/leanprover-community/mathlib4.git
cd mathlib4
git checkout 0df444a360eaa60ab8c11dca51a86af692955474
lake exe cache get
lake env python3 "$proof_dir/check.py"
```

The pinned mathlib uses Lean 4.33.1. The checker audits declarations from all three modules, including the final counterexample. Their axioms are `propext`, `Classical.choice`, and `Quot.sound`. For the original scaled-sum theorem alone, run `lake env lean "$proof_dir/MissingInterval.lean"`. To rebuild the PDF, run `typst compile cantor-projections.typ` in the paper directory.

Jacob Branch directed the investigation. OpenAI Codex developed the proof, formalization, and checks. This is a public preprint awaiting independent human review.
