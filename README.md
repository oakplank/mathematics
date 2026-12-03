# Mathematics

Research notes by Jacob Branch ([@oakplank](https://github.com/oakplank)).

## Erdős problem 217

In a hypothetical ten-point planar crescent the six pairs at the three least frequent distances must form one of two graphs. A sharp pentagon obstruction rules out one way of realizing the six most frequent distances. [Papers, diagram and exact checks](erdos/217/README.md)

## Erdős problem 284

For 43 distinct unit fractions summing to one, the largest possible smallest denominator is 23. For 45 terms it is 24. [Lists, exclusions and inverse bounds](erdos/284/README.md)

## Erdős problem 295

How many distinct fractions of the form $1/d$ does it take to add to 1? With every denominator at least 20, the minimum is 37. Raising the cutoff to 21 or 22 gives exact minima of 39 and 41, respectively. [Proofs, fraction lists, code and run outputs](erdos/295/README.md)

A preprint gives logarithmic excess length for almost every cutoff and a chain of denominators in every shortest sum, each exceeding the square of its predecessor. One external AI referee checked the main argument and identified a numerical citation to correct. The revised paper awaits human specialist review. [Preprint](erdos/295/typical-excess.pdf) · [Bounds on intervals of cutoffs](erdos/295/local-estimates.pdf)

Raising the denominator cutoff by one gives limiting frequencies of about 28.17% for a one-term increase and 71.83% for a two-term increase. Three consecutive one-term increases have density zero. [Successive cutoffs (PDF)](erdos/295/successive-cutoffs/step-frequencies.pdf)

A further exchange argument forces the denominator $2n$ into every shortest list at the next cutoff for almost every one-term increase. [Compulsory denominators](erdos/295/compulsory-denominators/README.md)

## Xie–Xu Conjecture 4.4

Two exact enumerations establish all three coefficient inequalities for additive 2-matroids of rank at most five. [Paper and verifiers](combinatorics/xie-xu-rank-five/README.md)

## Erdős problem 404

[No isolated points in the factorial-sum set](erdos/404/README.md) answers a follow-up question in Nathan Durfee’s note on sums of distinct factorials. Pick any point in the set and specify any finite number of its final base-$p$ digits. Another point in the set shares those digits.

The note contains the written proof, credits, and a Lean check of the new multiplicity bound. The question of whether the set contains a positive integer remains open.

A second note answers Durfee’s question about multiple zeros away from −2. One two-term factorial word has exactly two double zeros for each prime congruent to 1 or 4 modulo 5. [One-page proof](erdos/404/multiple-zeros.pdf) · [Lean certificate](erdos/404/QuarticWord.lean)

## Factorial divisibility and additive number theory

| Problem | Result and proof |
|---|---|
| [Erdős #400 · Factorial excess](erdos/400-factorial-excess/README.md) | The best uniform two-factor constant, with a complete Lean proof. A later paper raises the lower coefficient to 1.361 with a power saving in the exceptional count. [1.361 paper (PDF)](erdos/400-factorial-excess/logarithmic-exceptions/power-saving.pdf) [Sharp-constant paper (PDF)](erdos/400-factorial-excess/uniform-constant.pdf) · [Density paper (PDF)](erdos/400-factorial-excess/density-entropy.pdf) |
| [Erdős #396 · Central binomial divisibility](erdos/396-central-binomial-divisibility/README.md) | A strict ordinary upper-density gap for longer consecutive products. |
| [Erdős #401 · Factorials with allowed primes](erdos/401-factorials-with-allowed-primes/README.md) | The exact lower limit for the all-sufficiently-large-inputs variant. |
| [Erdős #404 · Factorial cancellation](erdos/404/odd-prime-positive-measure.md) | Positive measure at every odd prime for Durfee's cancellation set. |
| [Erdős #741 · Partitions of additive bases](erdos/741-partitions-of-additive-bases/README.md) | Sharp input and representation thresholds for positive lower-density splitting. |
| [Powers of two or three](additive-number-theory/sums-of-powers-of-two-or-three/README.md) | The typical minimum number of summands. |

## Hochman 4.10

The base-3 and base-4 Cantor sets with digits 0 and 1 form a planar set of dimension about 1.131. From a dense set of directions its entire shadow has zero length. [How the shadows work](fractal-geometry/hochman-4-10/guide.md) · [Paper and Lean proof](https://github.com/oakplank/zero-length-cantor-projections)

## Banaji–Yu Conjecture 4.5

Choose a number from each of several self-similar sets on the line and multiply them. When the input dimensions sum to more than one, the possible products have positive length. Lean verifies the full set theorem. [Explanation and example](fractal-geometry/banaji-yu-4-5/README.md) · [Paper and Lean proof](https://github.com/oakplank/banaji-yu-product-sets)

## Lindenstrauss–Meiri–Peres, Question 2

**Adding random points on a circle.** For an ergodic distribution with positive entropy under multiplication by an integer, the lower Hausdorff dimension of the sum of $n$ independent points increases to one. The proof gives one bound that also covers rare ergodic components. A two-digit example shows why average entropy misses the distinction. [Plain-English guide](fractal-geometry/lindenstrauss-meiri-peres-q2/README.md) · [Research preprint and partial Lean supplement](https://github.com/oakplank/lindenstrauss-meiri-peres-question-2)

## Lindenstrauss–Meiri–Peres, Question 4

How large can the successive sums of sets on a circle be? The paper constructs invariant sets of prescribed dimensions whose sums stay a fixed distance below dimension one, for every sequence on the convergent side of the authors’ criterion. [Explanation](fractal-geometry/lindenstrauss-meiri-peres-q4/README.md) · [Paper and Lean proof](https://github.com/oakplank/lindenstrauss-meiri-peres-question-4)

## Banaji–Yu Conjecture 4.6

Multiply independent random numbers drawn from self-similar distributions supported on the positive line. Their product has a density whenever their lower correlation dimensions sum to more than one. [Plain-English explanation](fractal-geometry/banaji-yu-4-6/README.md) · [Standalone paper and Lean proof](https://github.com/oakplank/banaji-yu-product-measures/releases/tag/v1.0.0)

## Banaji–Yu Question 5.11

Give the three digits $-1,0,1$ equal probabilities in base eight, then send each number $x$ to $x+x^2$. At frequencies $64^n$, the Fourier coefficients stay too large for the proposed decay bound. [Explanation](fractal-geometry/banaji-yu-5-11/README.md) · [Paper and Lean proof](https://github.com/oakplank/banaji-yu-fourier-decay)

## Badea–Grivaux, Question 5.6

**Which multipliers spread points evenly around a circle?** At base two, the multipliers $1,4,9,18,\ldots$ spread every doubling-invariant distribution with no point masses evenly in the limit of the averages. The nearby choices $1,3,7,15,\ldots$ do so only for the uniform input. The paper gives an exact rule for switching between the two and classifies successful increasing sequences for every base. The powers $1,3,9,27,\ldots$ at base two remain open. [Plain-English guide](fractal-geometry/badea-grivaux-5-6/README.md) · [Research preprint and Lean supplement](https://github.com/oakplank/haar-convergence-multiplier-sequences)

## Badea–Grivaux, Question 5.8

**When matrix images fail to become uniform.** For every pair of nonsingular integer matrices in dimension at least two, a typical probability invariant under the first matrix has no atoms, and its images under successive powers of the second matrix fail to approach uniform measure. In one example, two laws on the same line give opposite answers to the convergence test. [Plain-English guide](fractal-geometry/badea-grivaux-5-8/README.md) · [Research preprint and partial Lean supplement](https://github.com/oakplank/toral-pushforwards-badea-grivaux-5-8)

## Han Yu, Question 1.2

Each of two explicit numbers avoids even three equally spaced ones in binary. Their product has arbitrarily long runs of consecutive ones. [See how the digits multiply](number-theory/han-yu-1-2/README.md) · [Paper and Lean proof](https://github.com/oakplank/erdosian-binary-products)

## Expository construction of a binary circle semigroup

**How a binary circle semigroup misses one third.** An explicit set has Hausdorff dimension one, stays closed under addition modulo one and allows any ones to be erased. Its binary strings have long runs of zeros, which rule out one third. The note derives the general February 2018 counterexample from earlier work and explains why a free digit gives the opposite implication in the April arXiv version. [Plain-English guide](fractal-geometry/binary-circle-semigroups/README.md) · [Expository paper and Lean proofs](https://github.com/oakplank/binary-circle-semigroups)

## Binary and ternary digit sums

A proposed proof gives the exponent 0.98151276347… for exact equality of binary and ternary digit sums, including fixed index classes and shifts. [Paper and verification](number-theory/binary-ternary-digit-sums/README.md)
