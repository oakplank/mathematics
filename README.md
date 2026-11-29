# Mathematics

Research notes by Jacob Branch ([@oakplank](https://github.com/oakplank)).

## Erdős problem 284

For 43 distinct unit fractions summing to one, the largest possible smallest denominator is 23. For 45 terms it is 24. [Lists, exclusions and inverse bounds](erdos/284/README.md)

## Erdős problem 295

How many distinct fractions of the form $1/d$ does it take to add to 1? With every denominator at least 20, the minimum is 37. Raising the cutoff to 21 or 22 gives exact minima of 39 and 41, respectively. [Proofs, fraction lists, code and run outputs](erdos/295/README.md)

A preprint gives logarithmic excess length for almost every cutoff and a chain of denominators in every shortest sum, each exceeding the square of its predecessor. The full written proof awaits independent review. [Preprint](erdos/295/typical-excess.pdf) · [Bounds on intervals of cutoffs](erdos/295/local-estimates.pdf)

## Erdős problem 404

[No isolated points in the factorial-sum set](erdos/404/README.md) answers a follow-up question in Nathan Durfee’s note on sums of distinct factorials. Pick any point in the set and specify any finite number of its final base-$p$ digits. Another point in the set shares those digits.

The note contains the written proof, credits, and a Lean check of the new multiplicity bound. The question of whether the set contains a positive integer remains open.

A second note answers Durfee’s question about multiple zeros away from −2. One two-term factorial word has exactly two double zeros for each prime congruent to 1 or 4 modulo 5. [One-page proof](erdos/404/multiple-zeros.pdf) · [Lean certificate](erdos/404/QuarticWord.lean)
