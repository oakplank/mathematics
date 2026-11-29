# The largest possible smallest denominator

**With 43 distinct unit fractions summing to one, the largest possible smallest denominator is 23.** Write $f(k)$ for this maximum when the list contains exactly $k$ fractions. The answer $f(43)=23$ has two parts.

- **23 is possible.** A list of 43 distinct denominators starts at 23. Its reciprocals sum to one. Lean checked the list, and an independent integer calculation cleared its denominators and obtained equal numerator and denominator, both 15514830175808347953161392800. [Witness and Lean statement](Cutoff23.lean)
- **24 is impossible.** We divided all 43-term lists with denominators at least 24 into groups by the number of denominators above 74. The exhaustive program finished all 11 feasible groups and returned zero solutions after visiting 432,451,393 prefixes. With 11 or more denominators above 74, even the largest possible reciprocal sum is less than one. A fresh build of the same enumeration code repeated the exclusion with threshold 73. Both runs allow arbitrarily large denominators. The exclusion is a computational proof. Lean checked the witness. [Exact arithmetic checker](check.py) · [Partition logs](partitions) · [Enumeration source](../295/denominator_product.cpp)

Jacob Branch directed the investigation. OpenAI Codex derived the constructions and ran the searches and Lean checks.

## More finite values

**With 45 terms the largest possible smallest denominator is 24.** We found a list of 45 terms starting at 24. In the known 41-term list starting at 22, replace the first two fractions using
$$
\frac1{22}+\frac1{23}
=\frac1{37}+\frac1{55}+\frac1{60}+\frac1{66}+\frac1{84}+\frac1{982905}.
$$
All six denominators are available. Lean checked the identity, the list and its sum. To exclude minimum 25, the enumeration tested 6,426,458,742 prefixes, with zero solutions across all 12 feasible groups at threshold 78. The sum is already too small if 12 denominators exceed 78. The same program repeated the full exclusion at threshold 77. [45-term list, identity and harmonic bounds](Finite.lean) · [Exclusion logs](partitions) · [Exact checker](check.py)

The OEIS entry checked on November 28, 2026 lists lengths 3 through 29. The following twelve values follow from established results about the shortest list above each cutoff. If a list is too short, splitting its largest denominator into two larger denominators adds one term while preserving its sum and its minimum. [OEIS A402159](https://oeis.org/A402159) · [Prior cutoff results and credits](../295/README.md) · [General splitting proof in Lean](Inverse.lean)

| Length $k$ | 30 | 31 | 32 | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 | 41 | 42 | 43 | 44 | 45 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Largest minimum $f(k)$ | 16 | 16 | 17 | 17 | 18 | 18 | 19 | 20 | 20 | 21 | 21 | 22 | 22 or 23 | **23** | 23 or 24 | **24** |

At length 42, a list with minimum at least 23 would prove $f(42)=23$. Excluding every such list would prove $f(42)=22$. The cutoff-23 search left three groups open at that length.

The lower bound of 42 terms at cutoff 23 uses the additional completed 41-term partitions at threshold 72. The checker also reads those logs. The original search executable has SHA-256 `f7b3befaec6756b2cd192198c739ca71f81553ae34f1d1639b94cff013684519`.

## Behavior at large lengths

The classical first-order estimate is $f(k)\sim k/(e-1)$. This means the ratio tends to one. The preprint for problem 295 also gives the typical size of the difference. For almost every length $k$, the gap $k/(e-1)-f(k)$ lies between two positive multiples of $\log k$. The fraction of exceptions tends to zero. This is a corollary of the general #295 argument, which awaits independent expert review. [Detailed proof and source comparison](inverse.md) · [Problem 295 manuscript](../295/typical-excess.md) · [Croot’s first-order input](https://arxiv.org/pdf/math/9904181)

## Reproducing the finite results

From the repository root, run `python erdos/284/check.py` to check the two sums, the upper bounds on the reciprocal sums in the remaining groups, and the saved output for every required search group.

To repeat the searches on Linux with GCC, OpenMP and GMP, run the following commands from the same directory. Each invocation searches for one exact number of denominators above the threshold. A completed exclusion prints `found=0` and exits with status zero. A witness produces status 10.

~~~sh
g++ -O3 -std=c++17 -fopenmp erdos/295/denominator_product.cpp -lgmpxx -lgmp -o /tmp/erdos284-search
for threshold in 73 74; do
  for count in $(seq 0 10); do
    /tmp/erdos284-search 24 43 4 "$threshold" "$count" || exit $?
  done
done
for threshold in 77 78; do
  for count in $(seq 0 11); do
    /tmp/erdos284-search 25 45 4 "$threshold" "$count" || exit $?
  done
done
~~~

The Lean sources use the pinned Mathlib project in the neighboring `295` directory. From `erdos/295`, run `lake exe cache get`, then `lake env lean -DwarningAsError=true ../284/Finite.lean`. Repeat for `Cutoff23.lean` and `Inverse.lean`.
