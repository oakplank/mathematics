# Compulsory denominators in shortest Egyptian fraction expansions

Write one as a sum of distinct unit fractions and require every denominator to be at least $N$. Sometimes raising this cutoff by one increases the shortest possible length by exactly one. At almost every such step, **every** shortest list at the new cutoff contains $2N$. These steps have natural density $3-e$, about 28.17%. The proof gives further forced denominators in fixed intervals. The pointwise discrepancy in the original problem remains open. [Erdős problem 295](https://www.erdosproblems.com/295)

[Paper (PDF)](compulsory-denominators.pdf) · [Typesetting source](compulsory-denominators.typ) · [Earlier paper on step frequencies](../successive-cutoffs/step-frequencies.pdf)

The earlier paper supplies a bound on the holes in every shortest list and gives four-term rows of mass $3/(2N)$. The new exchange replaces a row with $N$ and $2N$. The full paper includes the rational-weight construction used for the interval conclusions.

Run `python check_optima.py` with Python 3.10 or later. The program checks every shortest list for cutoffs 4, 5, and 6 using exact fractions and an unbounded denominator search. Rebuild the PDF with `typst compile compulsory-denominators.typ`.

Jacob Branch directed the research. OpenAI Codex developed the proofs and checks. This preprint awaits independent human review.
