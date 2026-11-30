# Successive cutoffs in Erdős problem 295

When the least allowed denominator rises by one, the shortest sum gains one term at a limiting 28.17% of cutoffs and two at 71.83%. Three consecutive one-term increases have density zero. The pointwise excess question remains open.

[Paper (PDF)](step-frequencies.pdf) · [Full proof and sources](paper.md)

Run the exact examples with Python 3.10 or later.

```sh
python check_frequencies.py
python check_three_steps.py
```

With Lean 4.33.1 and the corresponding mathlib, run `lake env lean ThreeSteps.lean` and `lake env lean DivisorSuccessor.lean`. The files verify the displayed finite lemmas. The main theorems are analytic.
