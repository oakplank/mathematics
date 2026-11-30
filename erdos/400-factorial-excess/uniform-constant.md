# The best uniform two-factor constant in Erdős Problem 400

Jacob Branch (@oakplank), with proof development and checks by Codex. Research preprint, 29 November 2026.

For all integers $n\ge2$ and positive integers $a,b$ with $a!b!\mid n!$,

$$a+b-n\ \le\ \frac{22}{\log 524928}\log n.$$

Equality holds only for $n=524928$ and the unordered pair $\{a,b\}=\{230111,294839\}$. Here $\log$ is the natural logarithm. The coefficient is approximately $1.67033427$. In 2013 Noam Elkies reported this pair and Scott Carnahan tabulated it. The result here is the proof that **no other input gives as large a ratio**. [Elkies's comment and Carnahan's table](https://mathoverflow.net/questions/137920/how-ab-can-grow-when-ab-mid-n#comment356396_138124)

On page 77, Erdős and Graham singled out the best constant for two factorials before asking about typical values and averages. The uniform coefficient above applies to every $n\ge2$; at $n=1$ the ratio has zero denominator. For the strict inequality in the book this is the infimum of the permitted coefficients, since equality occurs at the displayed triple. The [asymptotic proof](pointwise-constant.md) gives the different leading coefficient $1/\log 2$ when one may discard an initial segment. The [density proof](density-entropy.md) treats almost every input. [Erdős and Graham, *Old and New Problems and Results in Combinatorial Number Theory*, p. 77](https://mathweb.ucsd.edu/~ronspubs/80_11_number_theory.pdf#page=73)

## Reducing all possible competitors to a finite set

To beat the example, an excess of $r$ needs to occur before $n$ gets too large. Divisibility by a power of two gives a lower bound on how early it can occur. For $r\ge128$ the required ranges do not overlap.

Write $r=a+b-n$. Only $r\ge1$ can compete. Set $m=n+r$. The hypothesis is equivalent to $(n+1)\cdots(n+r)\mid\binom ma$. Farhi proved that the least common multiple of the entries in row $m$ of Pascal's triangle is $\operatorname{lcm}(1,\ldots,m+1)/(m+1)$. Therefore

$$(n+1)\cdots(n+r+1)\mid\operatorname{lcm}(1,\ldots,n+r+1). \tag{1}$$

Since the product on the left equals $(r+1)!\binom{n+r+1}{r+1}$, its exponent at two is at least $v_2((r+1)!)=r+1-s_2(r+1)$, where $s_2$ counts the ones in binary. The largest power of two dividing the right side is at most $n+r+1$. Hence

$$n\ \ge\ 2^{\,r+1-s_2(r+1)}-r-1. \tag{2}$$

Only necessity of (1) is used in this proof. [Farhi's row identity](https://arxiv.org/abs/0906.2295)

For $r\ge128$, take $k$ with $2^k\le r<2^{k+1}$. Then $s_2(r+1)\le k+1\le 2^k/12\le r/12$. The middle comparison holds at $k=7$ and follows by induction thereafter. Also $\log_2(r+1)\le k+1\le r/12$. It follows from (2) that $n\ge2^{11r/12+1}-(r+1)\ge2^{11r/12}$. Since $524928^{12}<2^{240}<2^{242}$, this gives $n^{22}>524928^r$. All these inputs give a strictly smaller ratio.

For $1\le r<128$ the remaining checks use integers throughout. A competitor must satisfy (2), $r\le n$ (since $a,b\le n$), and $n^{22}\le524928^r$. These conditions give the following exhaustive intervals, totaling 3,877 pairs $(n,r)$. An empty interval eliminates that $r$. The final column counts the 150 inputs still allowed by (1) after testing the primes up to $r$. Larger primes can divide only one of the $r+1$ terms, so they cannot obstruct (1).

| Excess $r$ | First $n$ | Last $n$ | Inputs left by (1) |
|---:|---:|---:|---:|
|2|2|3|1|
|3|4|6|0|
|4|4|10|1|
|5|10|19|0|
|6|9|36|1|
|8|119|120|0|
|10|245|398|10|
|12|1011|1318|20|
|13|2034|2399|22|
|14|2033|4365|76|
|22|524265|524928|19|

For each surviving input take $r\le a\le\lfloor(n+r)/2\rfloor$ and $b=n+r-a$. This covers every unordered pair: a factorial argument cannot exceed $n$. Legendre's formula $v_p(t!)=\sum_{j\ge1}\lfloor t/p^j\rfloor$ decides divisibility exactly. It suffices to test the primes dividing $(n+1)\cdots(n+r)$, since $\binom ma$ is an integer and only those primes occur in the required divisor. The only passing triple is $(n,a,b)=(524928,230111,294839)$. Its excess is $22$, proving equality and uniqueness.

The [exhaustive checker](check_uniform_constant.py) reproduces the finite part. The numerical reduction, the factorial witness, and the infinite tail serve different roles: a witness alone gives a lower bound on the best constant, while (1), (2), and the exhaustive exclusions give the upper bound.

## Formal verification

In [SharpUniform.lean](SharpUniform.lean), theorem `best_log_constant` states directly that $22/\log 524928$ is the least real coefficient satisfying the original factorial inequality. Theorem `sharp_uniform` also identifies the equality case up to swapping the two arguments. Both compiled with Lean 4.33.1 and mathlib. The formalization covers every input $n\ge2$. It allows zero as a factorial argument as well. The positive equality example makes the sharp constant the same for the positive-argument convention.

The [row bound](BinaryBound.lean) starts from the original factorial divisibility. The [finite certificate](UniformConstant.lean) uses Lean's compiled evaluator, `native_decide`, for the exact witness, prime list, endpoints, and finite exclusions. The [infinite tail](UniformTail.lean) uses the first four terms in Legendre's valuation formula. The four files contain no `sorry` or added mathematical assumptions.

The [pinned Lean project](lakefile.toml) can be built from this directory with the following commands. The final command runs an independent integer enumeration.

~~~sh
lake exe cache get
lake build
python check_uniform_constant.py
~~~

The [alternative driver](check_uniform_lean.py) runs the same four Lean modules in a temporary directory with warnings treated as errors. Run it with **lake env python check_uniform_lean.py**.
