# Erdős #295 · Exact minima at cutoffs 20, 21 and 22

Jacob Branch ([@oakplank](https://github.com/oakplank)), November 2026.

Let $k(N)$ be the fewest distinct fractions $1/d$, with integer denominators $d\ge N$, that add to exactly 1. We find $k(20)=37$ and $k(22)=41$. Our earlier result was $k(21)=39$. Each minimum refers to a different set of allowed denominators. The general question about the growth of $k(N)$ remains open. [Tracker’s earlier bounds](https://www.erdosproblemaday.com/day/295-k17-exact)

## How often the minimum rises by one or two

Raising the cutoff by one increases the minimum by one with density $3-e$ and by two with density $e-2$. Three consecutive one-steps have density zero. [Paper (PDF)](successive-cutoffs/step-frequencies.pdf) · [Proof and checks](successive-cutoffs/README.md)

## Typical length and denominator growth

For almost every cutoff $N$, the minimum exceeds $(e-1)N$ by an amount of order $\log N$. At these cutoffs every shortest representation also contains a chain of order $\log N$ denominators, each exceeding the square of its predecessor. The companion gives bounds across entire intervals. One external AI referee read the main paper and checked its main steps. The 29 November revision corrects the coefficient in §§5 and 7. The companion had a lighter review. Both papers await human specialist review. [Referee report](https://www.erdosproblemaday.com/submission/6pv6gh) [Preprint PDF](typical-excess.pdf) · [Proof text](typical-excess.md) · [Companion PDF](local-estimates.pdf) · [Companion text](local-estimates.md)

Lean checks separate steps in the proof, including the corrected tail budget in §7. From this directory run `lake exe cache get`, then `lake env lean -DwarningAsError=true HeightLevels.lean`. The same command checks [interval divisibility](IntervalLcm.lean), [endpoint arithmetic](Endpoint.lean), [core error bounds](CoreHeight.lean), [tail groups](TailGroups.lean), [packing](ProfilePacking.lean), [inverse scales](ScaleRatio.lean) and [local heights](LocalHeight.lean).

## Cutoff 20 takes 37 fractions

Kyunghan Bae published a 38-term expansion. We found two 37-term expansions. The tracker credits Maxim Rakhmanov with finding the first list about 23 hours earlier and credits Branch with the second list. Its own search verified the minimum. [Tracker review and credit](https://www.erdosproblemaday.com/submission/mqucxc) The second list uses every denominator from 20 through 42, followed by 44, 45, 48, 50, 51, 52, 54, 55, 60, 62, 65, 87, 1976436 and 112165995770400. With common denominator 219060189739591200, its numerators add to exactly 219060189739591200. Two separately implemented exhaustive searches ruled out 36 terms. Splitting the largest denominator, as shown below, excludes every shorter list. [Bae’s certificates](https://github.com/qorud02/erdos-295-k18/blob/f1edd92177bb2fda9910d802c2e4b018fb595d9b/certificates-extension.json) · [Our two lists](Certificate.lean)

## Cutoff 22 takes 41 fractions

Start with our other 37-term list, the one with exactly three denominators above 64. Remove 20 and 21 and insert six denominators that the list did not use. The sum stays the same because

$$\frac1{20}+\frac1{21}=\frac1{50}+\frac1{55}+\frac1{60}+\frac1{66}+\frac1{70}+\frac1{75}=\frac{41}{420}.$$

The resulting 41 denominators all meet the cutoff of 22. A direct search found a different 41-term expansion. [Both lists and the identity in Lean](Certificate.lean)

To rule out 40 terms, group candidate lists by how many denominators exceed 70. If at least 11 exceed 70, the largest possible sum comes from 22 through 50 and 71 through 81. Even this sum falls below 1. For each remaining count from 0 through 10, the exhaustive search finished with zero solutions. The search imposes no upper limit on the largest denominator. The tracker reproduced all 11 outputs. Its own search stopped before completing length 40, so it marked the combined submission PARTIAL. [Initial tracker review](https://www.erdosproblemaday.com/submission/mqucxc)

On 29 November our separately written bounded-prefix verifier also excluded length 40. It exhausted 48,470 jobs, visited 3,748,912,279 prefixes and found zero solutions. It puts no cap on the last two denominators. This supplies a second completed implementation from the same AI-assisted investigation. The tracker controls its own verdict. [Run record](verification.txt) · [Second verifier](bounded_prefix_audit.cpp)

A third program also found zero 40-term lists. It groups small denominators by prime powers and bounds the reciprocal sum of the remaining terms. It finished all 34 jobs when splitting at 64, then all 32 jobs when splitting at 70. As a positive check at cutoff 22, it recovered the final pair from the first 39 terms of each 41-term witness. All three programs come from this project. [Proof and reproduction commands](prime-cover-verification.md) · [Complete outputs](prime-cover-results.txt)

## Earlier result at cutoff 21

Bae published a 39-term expansion. Our two exhaustive searches excluded 38 terms. The tracker confirmed the exclusion with its own program and marked the minimum VERIFIED. [Tracker verdict](https://www.erdosproblemaday.com/submission/wxgezu) [Earlier release](https://github.com/oakplank/mathematics/tree/d9897cf43cde8d23042ee749daf498a75bd6b01a/erdos/295)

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

**Why the second search finishes at 22.** If a prime $p$ divides the denominator of the reduced residual, it must divide some remaining denominator. A prefix with exactly one multiple of $p$ creates this obligation as well. The verifier tracks 12 such primes. It computes an upper bound for the sum of $s$ remaining reciprocals at or above $d$ that must cover the outstanding primes. For $d\le160$, it takes the larger bound from skipping $d$ or using $d$ and removing the primes it covers. With one term left, its denominator must be a multiple of the product of the outstanding primes. For $d>160$, the boundary estimate allows arbitrarily large denominators. All rounded bounds favor retaining the branch. A branch is discarded only when the upper bound is below the residual. The final pair is still checked exactly. At cutoff 22 the fourth-largest denominator is at most 244 and the third-largest is at most 247,906.

**A hand check of the third-largest bound.** Among all 37-term sums below one, the largest uses 22 through 55 followed by 57, 58 and 59. To see this, first omit any denominator at most 55 from the block 22 through 55. Even the largest possible sum in this case (omit 55 from 22 through 59) falls below the claimed maximum. If the whole block is present, consider the last triple. A triple starting at 57 or higher cannot beat $(57,58,59)$. If it starts at 56 with second entry at least 59, even $(56,59,60)$ falls below the maximum. With second entry 57, a last entry at most 61 takes the sum above one, and 62 already falls below the maximum. With second entry 58 the same crossing occurs at 60 and 61. The smallest positive deficit is therefore $G=273357930928650193/22589072645168372263200$. If the remaining three denominators start at $d$, their sum is at most $3/d$, so $d\le\lfloor3/G\rfloor=247906$. Lean checks the exact comparisons used in this case split. [Arithmetic certificate](Certificate.lean)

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
./audit 22 40 4 --split-dense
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
| 22 | 40 | 3,699,292,207 across 11 groups | 3,748,912,279 | Exactly 41 |

The second-verifier counts at 18–21 are from the November 27–28 versions identified in the run record. The November 29 version adds the cutoff-22 run.

To search for the cutoff-20 witnesses, run `./product 20 37 4 64 3` and `./product 20 37 4 64 4`. A positive run prints its first witness and exits with code 10. [Completed outputs and source hashes](verification.txt)

The first verifier used a 53-bit power-of-two scale. The second used a decimal scale of $10^{15}$ and partitioned at 24 chosen denominators. A coarser run of the second verifier independently reproduced the exclusion at cutoff 18. Exact rational sums and integer sums over the least common multiple agreed for all four prior upper certificates.

**Third check at 18.** The earlier authors supplied a general verifier for their prior exclusion of 32 terms. We compiled their source unchanged and ran it at 33 terms. It reported no solution after 4,475,959,477 states, 71,395,399,465 scanned candidates and 173,664,211 divisor candidates. For all 17 states that relied on divisor enumeration, trial division verified that every listed factor was prime and that the factors multiplied to the stated denominator. As a control, the same binary reproduced the published counts at 31 terms. [Unmodified verifier, pinned source](https://github.com/pw/erdosproblemaday-verification/blob/5b3b73db0f05e2534f8c979a293dee2ec8854c11/295/k18/verify_k18_gmp.cpp) · [Full result log](upstream-18-33.txt)

To repeat the third check, compile the linked source with `g++ -O3 -std=c++17 -pthread verify_k18_gmp.cpp -lgmpxx -lgmp -o verify_gmp`, then run `./verify_gmp 18 33 6 23`. This external program uses exit code 20 for a completed exclusion.

## Further bounds for individual cutoffs

The [first-crossing paper](harmonic-crossing/saturation-range.md) proves that one extra term is necessary at every cutoff from four through $2^{10^{1000}-3}$. Its [exact checker](harmonic-crossing/check_saturation_range.py) uses integer arithmetic and continued fractions. The question whether the extra number of terms tends to infinity remains open. Other notes give [a square-root exceptional-set estimate](exceptional-starts.md), [an upper bound with a denominator ceiling](capped-excess.md), and [a single-cutoff certificate at 10,000](single-cutoff.md). Written arguments and machine-checkable parts are identified in each note.

[Download the paper (PDF)](harmonic-crossing/saturation-range.pdf)
