# Erdős #295 · Exact minima at cutoffs 20, 21 and 22

Jacob Branch ([@oakplank](https://github.com/oakplank)), November 2026.

Let $k(N)$ be the fewest distinct fractions $1/d$, with integer denominators $d\ge N$, that add to exactly 1. We find $k(20)=37$ and $k(22)=41$. Our earlier result was $k(21)=39$. Each minimum refers to a different set of allowed denominators. The general question about the growth of $k(N)$ remains open. [Tracker’s earlier bounds](https://www.erdosproblemaday.com/day/295-k17-exact)

## Typical length and denominator growth

For almost every cutoff $N$, the minimum exceeds $(e-1)N$ by an amount of order $\log N$. At these cutoffs every shortest representation also contains a chain of order $\log N$ denominators, each exceeding the square of its predecessor. The companion gives bounds across entire intervals. The full analytic proofs await independent review. [Preprint PDF](typical-excess.pdf) · [Proof text](typical-excess.md) · [Companion PDF](local-estimates.pdf) · [Companion text](local-estimates.md)

Lean checks separate steps in the proof. From this directory run `lake exe cache get`, then `lake env lean -DwarningAsError=true HeightLevels.lean`. The same command checks [interval divisibility](IntervalLcm.lean), [endpoint arithmetic](Endpoint.lean), [core error bounds](CoreHeight.lean), [tail groups](TailGroups.lean), [packing](ProfilePacking.lean), [inverse scales](ScaleRatio.lean) and [local heights](LocalHeight.lean).

## Cutoff 20 takes 37 fractions

Kyunghan Bae published a 38-term expansion. We found two 37-term expansions. One uses every denominator from 20 through 42, followed by 44, 45, 48, 50, 51, 52, 54, 55, 60, 62, 65, 87, 1976436 and 112165995770400. With common denominator 219060189739591200, its numerators add to exactly 219060189739591200. Two separately implemented exhaustive searches ruled out 36 terms. Splitting the largest denominator, as shown below, excludes every shorter list. [Bae’s certificates](https://github.com/qorud02/erdos-295-k18/blob/f1edd92177bb2fda9910d802c2e4b018fb595d9b/certificates-extension.json) · [Our two lists](Certificate.lean)

## Cutoff 22 takes 41 fractions

Start with our other 37-term list, the one with exactly three denominators above 64. Remove 20 and 21 and insert six denominators that the list did not use. The sum stays the same because

$$\frac1{20}+\frac1{21}=\frac1{50}+\frac1{55}+\frac1{60}+\frac1{66}+\frac1{70}+\frac1{75}=\frac{41}{420}.$$

The resulting 41 denominators all meet the cutoff of 22. A direct search found a different 41-term expansion. [Both lists and the identity in Lean](Certificate.lean)

To rule out 40 terms, group candidate lists by how many denominators exceed 70. If at least 11 exceed 70, the largest possible sum comes from 22 through 50 and 71 through 81. Even this sum falls below 1. For each remaining count from 0 through 10, the exhaustive search finished with zero solutions. The search imposes no upper limit on the largest denominator. Together these 11 groups prove the lower bound. A second verifier timed out at cutoff 22. [All 11 outputs and the exact comparison](verification.txt)

## Earlier result at cutoff 21

Bae published a 39-term expansion. Our two exhaustive searches excluded 38 terms, establishing the minimum of 39. [Earlier release](https://github.com/oakplank/mathematics/tree/d9897cf43cde8d23042ee749daf498a75bd6b01a/erdos/295)

**Prior work checked on November 27, 2026.** OEIS A192881 requires the first denominator to equal the cutoff. Our exclusion covers every starting denominator at least 21, and Bae's example starts at 21. Thus the same minimum applies to both definitions. The OEIS source credits Max Alekseyev with the values 34 and 36 at 18 and 19 on October 26. Both the dated source export and the official data file end at 19. We reproduced those two values under the allowed-minimum definition. We found no previous exact value for 21 in the sources checked. [Dated OEIS source](https://github.com/oeis/oeisdata/blob/57bbd254e161585873f56950ff19ba6dc4aeb66c/seq/A192/A192881.seq) · [Official data](https://oeis.org/A192881/b192881.txt) · [Bae's release](https://github.com/qorud02/erdos-295-k18/tree/v1.2.0)

Excluding one length rules out every shorter list at the same cutoff. Split its largest denominator $d$ using $1/d=1/(d+1)+1/(d(d+1))$. For $d\ge2$ the new denominators are distinct and larger than every surviving denominator. Repeating the split would produce a list of the excluded length.

## How the exhaustive checks work

**First search.** Take the denominators in increasing order. After fixing a prefix, let $r$ be the sum still needed and let $s$ be the number of remaining terms. A prime dividing just one denominator in the prefix must divide a denominator in the remaining list. To see this, clear denominators using their least common multiple. If that prime divided only one denominator in the whole list, exactly one summand would be nonzero modulo the prime. The sum cannot then equal the common multiple. The product $P$ of the tracked primes with this property therefore divides the product of the remaining denominators.

If the next denominator is at least $d$, an upper bound on the remaining sum is

$$\sum_{j=0}^{s-2}\frac1{d+j}
+\min\left(\frac1{d+s-1},\frac{d(d+1)\cdots(d+s-2)}P\right).$$

Lower each of the smallest $s-1$ denominators to its individual minimum and increase the largest to preserve the product. The reciprocal sum can only increase. For $0<u\le a\le b$, the increase from replacing $a,b$ by $u,ab/u$ is $(a-u)(b-u)/(uab)\ge0$. This proves the bound. If it falls below the required sum, skip the whole branch. The integer code rounds partial sums outward. At the last term it checks whether the denominator interval contains an allowed multiple of the remaining primes. It decides surviving candidates with exact rational arithmetic. [First verifier](denominator_product.cpp)

At cutoff 22 the first program groups candidate lists by the exact number of denominators above 70. For a tracked prime $p$ with $p^2>70$, it checks whether a nonempty subset of the eligible multiples $pm\le70$ can make $\sum 1/m$ zero modulo $p$. If none can, using any such multiple forces a denominator above 70 to contain $p$. To finish a wide two-term search for $a/b=1/x+1/y$, the program enumerates divisors using $(ax-b)(ay-b)=b^2$. It checks the exact fraction sum before reporting a witness. [Grouping code](threshold_partition.hpp) · [Divisor search](pair_divisors.hpp)

**Second search.** At cutoff 18 the largest sum of any 30 terms is the sum of the reciprocals from 18 through 47. Its deficit below 1 is positive. Three terms must fill that gap, so the third-largest denominator is at most 1,888. Only the last two may exceed this bound. The same argument bounds the third-largest denominator by 726 for 38 terms at cutoff 21.

The second program obtains prime divisors from the exact reduced residual at a fixed search depth. As long as later chosen denominators avoid these primes, their product must divide the product of the $s$ remaining denominators. At least one is therefore at least the $s$-th root of this product. The program uses this root bound to limit the first denominator of the last pair. For a positive reduced remainder $a/b$, the two-term check ranges over $b/a<x<2b/a$ subject to the required minimum. For each possible $x$, it asks whether $bx/(ax-b)$ is an integer greater than $x$. Broad intervals are handled with arbitrary-size integers. If the harmonic deficit before the last three terms is nonpositive, the program first bounds the fourth-largest denominator using the positive deficit before the last four terms. It then finds the smallest strictly positive deficit over all admissible prefixes ending at that fourth-largest denominator. These prefixes form a finite set. The smallest deficit gives a finite bound for the third-largest denominator. The full runs are recorded below. [Second verifier](bounded_prefix_audit.cpp)

**Authorship.** Jacob Branch directed the investigation. OpenAI Codex (GPT-6.2 Astra) developed the search arguments, wrote and ran both C++ verifiers, and prepared the Lean checks and this note. Both programs were written in the same AI-assisted investigation. Independent reproduction is welcome.

**Formal verification.** Lean checks all four new expansions and the four earlier upper certificates as exact rational sums, including length, strict order and first denominator. It also checks the replacement identity, the numerical bound for 11 large denominators at cutoff 22, the product-preserving inequality and the splitting identity. The lower bounds are computational proofs from the C++ enumerations. [Lean source](Certificate.lean)

The exact two-term identity and the quadratic bound used for wide intervals are established search techniques. Bae documents both in his search notes. Credit for the known expansions belongs to Bae and the earlier constructors he cites. [Bae's search notes](https://github.com/qorud02/erdos-295-k18/blob/f1edd92177bb2fda9910d802c2e4b018fb595d9b/SEARCH_STATUS.md) · [Construction history](https://github.com/qorud02/erdos-295-k18/blob/f1edd92177bb2fda9910d802c2e4b018fb595d9b/EXTENSION.md)

## Reproduce

On Linux with GCC, OpenMP and the GMP development package, run these commands in this directory.

```sh
g++ -O3 -std=c++17 -fopenmp denominator_product.cpp -lgmpxx -lgmp -o product
g++ -O3 -std=c++17 -fopenmp bounded_prefix_audit.cpp -lgmpxx -lgmp -o audit
./product 18 33 4
./audit 18 33 4
./product 19 35 4
./audit 19 35 4
./product 20 36 4
./audit 20 36 4
./product 21 38 4
./audit 21 38 4
for count in $(seq 0 10); do ./product 22 40 4 70 "$count" || exit 1; done
```

The first three arguments are the minimum denominator, the exact number of terms and the number of threads. The last two arguments to the grouped search set the threshold and the exact count above it. A completed negative run prints `found=0` or `hits=0`. An interrupted run gives no verdict. For a positive control use minimum 4 and 8 terms, which both programs accept. For a previously established negative control use minimum 18 and 32 terms. The Lean file was checked with Lean 4.33.1 and Mathlib revision `0df444a360eaa60ab8c11dca51a86af692955474`. With Lean installed via elan, run the following in this directory.

```sh
lake exe cache get
lake env lean -DwarningAsError=true Certificate.lean
```

## Completed checks

| Minimum denominator | Length excluded | First verifier prefixes | Second verifier prefixes | Exact minimum |
|---:|---:|---:|---:|---|
| 18 | 33 | 721,546,366 | 618,648,731 | Exactly 34 |
| 19 | 35 | 7,947,035,898 | 8,679,478,672 | Exactly 36 |
| 20 | 36 | 107,796,487 | 239,703,226 | Exactly 37 |
| 21 | 38 | 1,369,013,745 | 3,455,282,044 | Exactly 39 |
| 22 | 40 | 3,699,292,207 across 11 groups | Timed out | Exactly 41 |

To search for the cutoff-20 witnesses, run `./product 20 37 4 64 3` and `./product 20 37 4 64 4`. A positive run prints its first witness and exits with code 10. [Completed outputs and source hashes](verification.txt)

The first verifier used a 53-bit power-of-two scale. The second used a decimal scale of $10^{15}$ and partitioned at 24 chosen denominators. A coarser run of the second verifier independently reproduced the exclusion at cutoff 18. Exact rational sums and integer sums over the least common multiple agreed for all four prior upper certificates.

**Third check at 18.** The earlier authors supplied a general verifier for their prior exclusion of 32 terms. We compiled their source unchanged and ran it at 33 terms. It reported no solution after 4,475,959,477 states, 71,395,399,465 scanned candidates and 173,664,211 divisor candidates. For all 17 states that relied on divisor enumeration, trial division verified that every listed factor was prime and that the factors multiplied to the stated denominator. As a control, the same binary reproduced the published counts at 31 terms. [Unmodified verifier, pinned source](https://github.com/pw/erdosproblemaday-verification/blob/5b3b73db0f05e2534f8c979a293dee2ec8854c11/295/k18/verify_k18_gmp.cpp) · [Full result log](upstream-18-33.txt)

To repeat the third check, compile the linked source with `g++ -O3 -std=c++17 -pthread verify_k18_gmp.cpp -lgmpxx -lgmp -o verify_gmp`, then run `./verify_gmp 18 33 6 23`. This external program uses exit code 20 for a completed exclusion.

## Further bounds for individual cutoffs

The [first-crossing paper](harmonic-crossing/saturation-range.md) proves that one extra term is necessary at every cutoff from four through $2^{10^{1000}-3}$. Its [exact checker](harmonic-crossing/check_saturation_range.py) uses integer arithmetic and continued fractions. The question whether the extra number of terms tends to infinity remains open. Other notes give [a square-root exceptional-set estimate](exceptional-starts.md), [an upper bound with a denominator ceiling](capped-excess.md), and [a single-cutoff certificate at 10,000](single-cutoff.md). Written arguments and machine-checkable parts are identified in each note.

[Download the paper (PDF)](harmonic-crossing/saturation-range.pdf)
