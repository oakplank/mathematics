# Erdős #741 · Partitions of additive bases

Jacob Branch with OpenAI Codex. These preprints build on prior results of Pauzner, Larsen, and Alexeev, Putterman, Sawhney, Sellke and Valiant. They concern lower density and stronger restrictions on the input. The unrestricted lower-density question already has a negative answer. [Problem and discussion](https://www.erdosproblems.com/forum/thread/741)

- [Random partitions and positive lower density](lower-density.md) gives a sharp one-quarter bound for sparse inputs.
- [Sharp growth threshold](sharp-splitting.md) determines when a bound on the size of the input guarantees splitting.
- [A uniformly sparse exact additive basis](exact-basis.md) represents every integer but resists every partition.
- [Representation threshold](representation-threshold.md) determines the scale at which multiplicity by itself guarantees positive lower density for both colors.

The complete arguments are written proofs awaiting specialist review. [Lean row lemma](IntersectingTranslates.lean) · [Exact basis checks](check_exact_basis_rows.py) · [Input-threshold checks](check_sharp_splitting.py) · [Random partition checks](check_lower_density.py)

[Download the paper (PDF)](representation-threshold.pdf)
