# A prime-power search for 40 terms at cutoff 22

The search counted zero lists of 40 distinct integers at least 22 whose reciprocals sum to one. It completed at two different boundaries, 64 and 70. Together with either of the two 41-term lists in [Certificate.lean](Certificate.lean), the result gives the exact minimum of 41. Splitting the largest denominator `d` into `d+1` and `d(d+1)` increases the length by one and preserves the sum, distinctness and the cutoff. Thus excluding length 40 excludes every shorter length. [Run output and source digests](prime-cover-results.txt)

Jacob Branch directed this investigation. An OpenAI Codex agent wrote this program after inspecting the earlier implementations. It uses its own code, including a new way to bound the sum of a tail. This is an additional author-side check for the reviewers. Their published verdict is theirs to update.

## Exhaustiveness

1. Fix the number `t` of denominators above 64. If there are enough integers below or equal to 64 for the other slots, the largest possible sum is bounded by taking the smallest available denominators in each range. Exact rational arithmetic leaves precisely `t = 0,...,12`.
2. The program partitions denominators from 22 to 64 into groups of multiples of pairwise coprime prime powers and leftover singletons. It tries every subset of each group. For a group associated to a prime power `q`, compute its sum as a reduced fraction. If its denominator is divisible by `q`, at least one denominator above 64 must also be divisible by `q`. Indeed, the other small groups have denominators with lower exponent at that prime. Adding fractions with lower exponent cannot cancel the highest power of the prime. A required power can be dropped once a large denominator divisible by it has been selected. Dropping a requirement can only enlarge the remaining search.
3. To upper-bound a tail of `r` denominators starting at `L`, assign every still-required prime power to one of the denominators it divides. If a slot receives powers of product `P`, its reciprocal is at most `1 / (ceil(L/P) P)`. If `k` slots receive powers, bound the other `r-k` terms by the reciprocal sum from `L` through `L+r-k-1`. The program takes the **maximum** over all partitions of the powers into at most `r` nonempty groups. For speed it does this for two disjoint sets of powers and takes the smaller of the two valid upper bounds. Rounding `L` down to a tabulated value also gives an upper bound. These relaxations can retain extra candidates.
4. After the small terms, enumerate the remaining denominators in increasing order. For positive remaining sum `R` and at least two slots, the next denominator `x` satisfies `1/R < x <= r/R`. At each step the sum of the next `r` consecutive unit fractions also bounds the possible sum. All fixed-point tests enclose the exact residual. For scale `S = 2^51`, if `u = sum(floor(S/d))` over `j` chosen denominators, then `S-u-j <= S R <= S-u`. Reciprocal upper bounds are rounded upward. Products used for size bounds can be saturated at `S`, which only weakens those bounds. When a product used to check divisibility saturates, the corresponding tested denominator is bounded above by `S`, or the test is skipped. Any admitted candidate is checked exactly.
5. With two slots, a bounded scan tests possible `x` and checks exactly whether the last residual is the reciprocal of an integer greater than `x`. For wide ranges, write `R=a/b` in lowest terms. The identity `(ax-b)(ay-b)=b²` reduces the search to positive divisors `t<b` of `b²` with `t ≡ -b (mod a)` and `(t+b)/a` at least the next allowed denominator. These conditions are also sufficient since `gcd(a,b)=1`. The program factors `b` using the prefix denominators, splits the prime powers of `b²` into two sets, and joins their divisors by residue. One additional shortcut uses `ax-b | x²`, which follows from `ax-b | bx` and `gcd(a,ax-b)=1`. The small-root bound is applied only on the decreasing side of `x²-ax+b`. GMP integers handle the final denominators.
6. For a fixed tail size, optional jobs split surviving prefixes by their enumeration index modulo the job count at a fixed depth. Every such prefix occurs in exactly one job. The Python driver demands a successful exit and a completion line for every required job. An interior range that exceeds the program's work limit aborts the job. The cutoff-22 run completed without hitting that limit.

[Search code](prime_cover_search.cpp) · [Run driver](check_prime_cover.py) · [Complete outputs](prime-cover-results.txt)

## Reproduction

Use 64-bit Linux, Python 3, a C++17 compiler and the GMP development libraries. From this directory run the following commands. The `8` controls the number of concurrent processes.

```sh
g++ -O3 -std=c++17 prime_cover_search.cpp -lgmpxx -lgmp -o prime-cover
python3 check_prime_cover.py ./prime-cover 4 8 13 1 results
python3 check_prime_cover.py ./prime-cover 6 11 20 1 results
python3 check_prime_cover.py ./prime-cover 22 40 64 8 results
python3 check_prime_cover.py ./prime-cover 22 40 70 8 results
```

The first two controls count 77 and 4 actual lists, respectively. The driver independently computes each count by exact rational recursion and compares each tail-size subtotal. As an additional test of the large-denominator code, supplying the first 39 denominators of each published 41-term list to `--pair` produced one completion in each case. The input to this mode is the minimum allowed next denominator followed by the chosen prefix, all separated by whitespace. Set that minimum to one plus the largest denominator in the prefix.
