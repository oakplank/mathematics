# A test for one cutoff in Erdős problem 295

Jacob Branch directed this investigation. OpenAI Codex (GPT-6.2 Astra) derived the reduction and wrote the checkers. Research note, November 28, 2026.

**Result.** A sum of distinct unit fractions with all denominators at least 10,000 needs at least **17,185 terms** to equal 1. A consecutive-sum comparison alone gives 17,182. The test also gives a necessary condition for infinitely many exceptions to the Erdős conjecture. It uses a single block of consecutive fractions at each cutoff. The general question is open. [Problem statement](https://www.erdosproblems.com/295)

## Why a short list is testable

Write $s(U)=\sum_{d\in U}1/d$. Fix integers $N\ge2$, $k\ge1$ and $T>M=N+k-1$. The $k$ largest allowed fractions use the block $J=\{N,\ldots,M\}$. Put $\alpha=s(J)=A/D$ in lowest terms and $\delta=\alpha-1$. If $\delta<0$, every list of this length falls short.

Suppose a set $S$ of $k$ distinct denominators at least $N$ satisfies $s(S)=1$. Let $t=|J\setminus S|$ and $r=|S\cap(T,\infty)|$. The $t$ holes in the block match the $t$ terms outside it. Subtracting the two sums and adding and subtracting $t/M$ gives
$$
\delta=\sum_{h\in J\setminus S}(1/h-1/M)+
        \sum_{f\in S\setminus J}(1/M-1/f)
\ \ge\ \frac{t(t-1)}{2M^2}+r(1/M-1/T).
$$
Indeed, the distinct distances $M-h$ sum to at least $0+\cdots+(t-1)$, and $1/h-1/M\ge (M-h)/M^2$. Each term above $T$ costs at least $1/M-1/T$. The harmonic loss identity and its use to bound the number of large terms already appear in tienxion’s note. [Prior work, §1](https://github.com/tienxion/ai-erdos/blob/f617fef443d3cdd94d23243f664d4c3b4d990881/erdos295_reviewed_lower_bounds.pdf)

For each possible $r$, this inequality gives an upper bound $t_*$ on $t$. Let $B=S\cap[N,T]$. The edit $e=\alpha-s(B)$ has at most $t_*$ positive terms with denominators at most $M$, and at most $t_*-r$ negative terms with denominators at most $T$. Clearing denominators bounds the reduced denominator of $u=1+e$ by $E_0=M^{t_*}T^{t_*-r}$. The exact identity $u-\alpha=1-s(B)$ gives the sum of the remaining $r$ fractions.

## Bound the remaining denominators one at a time

Let $L$ be the largest digit after the integer part in the canonical finite continued fraction of $\alpha$, or zero if $\alpha$ is an integer. For every rational $p/q\ne\alpha$ in lowest terms, $q>0$,
$$
|\alpha-p/q|\ \ge\ \frac{1}{(L+2)q^2}.
$$
For an integer target, use $|\alpha-p/q|\ge1/q$. Otherwise a fraction with error below $1/(2q^2)$ must be a convergent, by Legendre’s theorem. For a nonterminal convergent $p_j/q_j$, the determinant identity for successive convergents gives $1/(q_j^2|\alpha-p_j/q_j|)=\alpha_{j+1}+q_{j-1}/q_j$, where $\alpha_{j+1}$ is the remaining continued fraction. Its integer part is at most $L$ and $0\le q_{j-1}/q_j\le1$. This proves the bound. [Legendre’s theorem in Mathlib](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/DiophantineApproximation/Basic.html#Real.exists_rat_eq_convergent)

If $j>0$ terms remain and their smallest denominator is $y$, their sum is positive and at most $j/y$. If the current $u$ has denominator at most $E$, the gap bound gives $y\le j(L+2)E^2$. Subtract $1/y$ from $u$. Its new denominator is at most $E y$, so update $E$ to $j(L+2)E^3$. After the last subtraction $u=\alpha$, and its denominator must equal $D$. Thus a final bound $E<D$ excludes the whole class $r$. For $r=0$, compare $E_0$ with $D$ directly. This argument puts no upper limit on the denominators initially allowed.

A second checker obtains $s(J)$ by clearing a least common multiple. For fixed $r,t$, it bounds the loss below by removing the last $t$ block terms and inserting the first $t-r$ terms after $M$ and the first $r$ terms after $T$. Allowing overlap in these two comparison lists only weakens the lower bound on loss. The loss increases with $t$; its minimum at $t=r$ increases with $r$. For each denominator cap $E<D$, this checker brackets $\alpha$ by fractions $a/b<c/d$ with $bc-ad=1$, $b,d\le E$ and $b+d>E$. No fraction $p/q$ between them has $q\le E$, since $q=d(bp-aq)+b(cq-dp)\ge b+d$. Hence $u-\alpha\ge c/d-\alpha$, and this positive gap gives a direct upper bound on $y$. [Digit checker](single_cutoff.py) · [Neighboring-fractions checker](check_single_cutoff.py) · [Lean lemmas](SingleCutoff.lean)

## Exact checks

| Minimum denominator | Consecutive-sum lower bound | Lower bound obtained | Check |
|---:|---:|---:|---|
| 10,000 | 17,182 | **17,185** | Both methods |
| 12,007 | 20,631 | **20,634** | Held-out cutoff. The neighboring-fractions method excludes 20,633 |
| 30,000 | 51,548 | **51,551** | Both methods |

At $N=10{,}000,\ k=17{,}184,\ T=8M$, $D$ needs 39,235 bits and $L=58{,}812$. Only $r=0,1,2$ fit the loss budget. The first checker bounds the final denominator by integers of 10,810, 24,504 and 36,558 bits, respectively. Each is too small. Both checkers are inconclusive one length higher. An exclusion at length $k$ rules out all shorter lengths: splitting the largest term $1/d=1/(d+1)+1/(d(d+1))$ adds one term and preserves distinctness for $d\ge2$.

Both methods retain the known 37-term solution at cutoff 20. Exhaustive small rational examples independently test the digit inequality and the neighboring-fractions gaps. Lean checks the determinant argument and the full denominator recurrence for ordered lists of positive integers, assuming the one-sided gap inequality and the initial denominator bound. The numerical inputs, the initial bound from the harmonic loss identity and the asymptotic argument are outside that formalization. Reproduce the first numerical result with either command from the repository root.

~~~text
python erdos/295/single_cutoff.py 10000 17184
python erdos/295/check_single_cutoff.py 10000 17184
~~~

## What an infinite family of exceptions would require

Let $k(N)$ be the minimum length. Let $M_N$ be the first endpoint such that the reciprocal sum $\alpha_N$ of $J_N=[N,M_N]\cap\mathbb Z$ reaches 1. This number uses only the cutoff. Let $D_N$ be its reduced denominator and $L_N$ its largest noninitial continued-fraction digit.

**Claim.** Fix $C\ge0$. Every sufficiently large $N$ with $k(N)\le(e-1)N+C$ satisfies $\log(L_N+2)\ge c_C N$ for some $c_C>0$ depending only on $C$. In particular, a proof that $\log(L_N+2)=o(N)$ as $N\to\infty$ would settle #295.

1. Integral bounds give $\sum_{d=N}^M1/d=\log(M/N)+O(1/N)$ uniformly for $M\ge N$. At the first crossing $1\le\alpha_N<1+1/M_N$, so $M_N=eN+O(1)$. A shortest exceptional list has $k\ge|J_N|$ by maximality of the consecutive sum and $k-|J_N|=O_C(1)$. Its same-length block has excess sum $O_C(1/N)$.
2. Apply the loss bound to that same-length block with $T=8(N+k-1)$. It gives $r=O_C(1)$ and $t=O_C(\sqrt N)$. Switching the comparison block back to $J_N$ changes at most $O_C(1)$ edits. Consequently $u=1+\alpha_N-s(B)$ has denominator at most $E_0=\exp(O_C(\sqrt N\log N))$. Its gap above $\alpha_N$ is still the sum of the tail.
3. For large $N$, $M_N/2>N$. Each prime in $(M_N/2,M_N]$ occurs as a denominator exactly once in $J_N$, with no second multiple. Clearing the block’s least common multiple and reducing modulo that prime shows it divides $D_N$. The prime number theorem gives $\log D_N\ge(e/2+o(1))N$.
4. If $r=0$, this contradicts $D_N\le E_0$ for large $N$. Otherwise iteration of the denominator bound gives $D_N\le E_0^{3^r}[r(L_N+2)]^{(3^r-1)/2}$. Taking logarithms and using the fixed upper bound on $r$ proves the claim.

**A narrower sufficient target.** An infinite sequence of bounded-excess starts would also give, along a subsequence, upper approximations $p_N/q_N>\alpha_N$ with $\log q_N=o(N)$ and $0<p_N/q_N-\alpha_N\le\exp(-cN)$ for some $c>0$. To see this, take a subsequence with fixed tail count and sorted denominators $y_1<\cdots<y_r$ such that each $(\log y_i)/N$ has a limit in $[0,\infty]$. The product bound $D_N\le E_0\prod_i y_i$ forces at least one positive limit. Before the first such term, the current approximant has denominator $\le E_0\prod_{j<i} y_j=\exp(o(N))$. Its positive error is at most $r/y_i$, which proves the assertion. Ruling out just these one-sided approximations for the specified block sums would suffice.

**Open step.** We have no uniform estimate excluding those approximations. Large reduced denominators alone cannot supply one: for $Y>2$ the rational $(Y-1)/Y$ has upper approximation 1 with error $1/Y$. Any proof must use more about the harmonic block. The finite checks establish lower bounds; they do not give matching lists, a rate valid for all cutoffs, or priority over the literature.
