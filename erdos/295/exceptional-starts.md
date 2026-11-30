# A square-root bound for exceptional starts in Erdős #295

Research note, 28 November 2026. Jacob Branch directed the investigation. OpenAI Codex developed the argument and wrote the note. The argument has not received external review.

Let $k(N)$ be the minimum number of distinct integers at least $N$ whose reciprocals sum to 1. For fixed $C\ge0$, put

$$E_C(X)=\#\{2\le N\le X:k(N)\le(e-1)N+C\}.$$

**Claim.** For some finite $A_C$ depending only on $C$,

$$E_C(X)\ll_C \sqrt X\,(\log X)^{A_C}.$$

In particular $E_C(X)\ll_{C,\varepsilon}X^{1/2+\varepsilon}$ for every $\varepsilon>0$. Erdős's question would require $E_C(X)$ to stay bounded for each fixed $C$.

For example, fix an allowance of ten extra fractions above $(e-1)N$. This result bounds how many cutoffs up to $X$ can meet that allowance. It allows an unbounded sequence of isolated cutoffs. The same bound holds for every fixed allowance. For certain small allowances the earlier note already proves finiteness.

**Prior work.** Theorem 4 of tienxion's revised September 5 note gives exponent $17/30+\varepsilon$. Its proof groups the large denominators by size, compares two representations, and uses primes **in** a short interval to separate their starting points. We retain the grouping and comparison. The change is to count large prime **divisors of the product** of a short interval. The numbers in the interval may be composite. A binomial coefficient gives enough such prime divisors at the square-root scale. The derivation below includes the preliminary estimates needed for this version. [tienxion, Theorem 4 and §8, pinned PDF](https://github.com/tienxion/ai-erdos/blob/f617fef443d3cdd94d23243f664d4c3b4d990881/erdos295_reviewed_lower_bounds.pdf) · [Problem statement](https://www.erdosproblems.com/295)

## 1. The short-interval product

Use natural logarithms. In this section take integers $X\le n<n+d\le2X$. Suppose
$\sqrt X(\log X)^2\le d\le KX/\log X$ for a fixed $K$. Let $P$ be the product of the distinct primes $p>4d$ dividing some integer in $[n,n+d)$. Uniformly in this range,

$$\log P\ \ge\ d\log(n/d)-O(d). \tag{1}$$

Indeed $\binom{n+d-1}{d}\ge(n/d)^d$. For each prime $p$, the exponent of $p$ in this binomial coefficient is at most $\lfloor\log(2X)/\log p\rfloor$. This follows by subtracting the three factorial valuations; each prime power contributes 0 or 1. Thus the primes $p\le4d$ contribute at most $\pi(4d)\log(2X)=O(d)$ to its logarithm, by Chebyshev's bound $\pi(y)\ll y/\log y$. For $p>4d$, at most one integer in the numerator interval is a multiple of $p$, and $p^2>2X$. The denominator $d!$ has no such prime. This proves (1). In particular $\log P/d$ tends uniformly to infinity, since $n/d\ge(\log X)/K$.

For a small illustration of the change in method, take the lower endpoint numbers 68 and 69. Both are composite, yet 68 supplies the prime 17. If the upper endpoint numbers are 185 through 190, the only other multiple of 17 is 187. Their contribution is $1/68-1/187=7/748$, whose reduced denominator still contains 17. All the other endpoint numbers are coprime to 17. Section 3 uses this observation for many primes at once.

## 2. Short nearly minimal representations

Consider just the starts $N\in[X,2X]$ counted by $E_C$. Choose one representing set $A$ per start, with $k=|A|\le(e-1)N+C$. All constants below may depend on $C$. For every finite set $S$, write $s(S)=\sum_{a\in S}1/a$.

Let $J=[N,N+k-1]\cap\mathbb Z$, with right endpoint $M_0$. Since $1\le s(J)=\log(1+k/N)+O(1/N)$, we have $M_0=eN+O_C(1)$ and $0\le s(J)-1=O_C(1/N)$. The exact difference is

$$s(J)-1=\sum_{h\in J\setminus A}(1/h-1/M_0)+\sum_{f\in A\setminus J}(1/M_0-1/f).$$

Every term on the right is nonnegative. Each omission $h\in[1.6N,1.8N]$, and each addition $f\ge3.2N$, costs at least $c/N$ for some absolute $c>0$ and large $N$. Thus both counts are $O_C(1)$.

By the prime number theorem the primes $p\in[1.6N,1.8N]$ have total logarithm $(0.2+o(1))N$. All but $O_C(1)$ occur in $A$. Every such $p\in A$ divides another denominator in $A$: otherwise clearing denominators in $s(A)=1$ leaves exactly one nonzero term modulo $p$. That other multiple is at least $3.2N$. There are only $O_C(1)$ such denominators. Their product is divisible by these distinct primes. Hence some denominator in $A$ has logarithm $\gg_C X$.

Call the elements above $N^2$ the **tail**, and put $B=A\cap[N,N^2]$. We have $1\le |A\setminus B|\le Q$ for a fixed integer $Q=Q(C)$ and large $X$. The upper bound follows from the count above $3.2N$, and the lower follows from the exponential denominator just proved.

Put $L=N+|B|-1=eN+O_C(1)$ and $I=[N,L]\cap\mathbb Z$. At its fixed cardinality $B$ has reciprocal sum at most $s(I)$. Also $s(I)-s(B)\le s(J)-1+Q/N^2=O_C(1/N)$. If $t=|I\setminus B|=|B\setminus I|$, the omissions alone cost at least $t(t-1)/(2L^2)$ by the same difference identity. Therefore $|I\mathbin{\triangle}B|=O_C(\sqrt X)$.

We also need an upper bound on the tail heights. The reduced denominator $v$ of $1-s(B)$ divides $\operatorname{lcm}(1,\ldots,L)\prod_{f\in B\setminus I} f$. The logarithm of the least common multiple is $O(L)$ by Chebyshev's bound on prime powers. Each extra factor is at most $4X^2$ and there are $O_C(\sqrt X)$, so $\log v=O_C(X)$. If a positive rational with denominator dividing $v$ is a sum of $r$ remaining unit fractions, the smallest remaining denominator is at most $rv$. After choosing it, a denominator of the next residual divides $v$ times the chosen denominator. Iterating at most $Q$ times gives $\log a\le K_C X$ for every tail denominator. At least one has $\log a\ge c_C X$, as shown above.

## 3. Comparing two starts

Put $H=\sqrt X(\log X)^2$ and $R=100(Q+1)$. In a family of representations, partition each tail into high terms $G$, lower terms $Y$, and already processed terms $Z$. Suppose $s(Z)$ is constant throughout the family, $G$ is nonempty, and

$$\log a\ge h\ \ (a\in G),\qquad \log a<\ell\ \ (a\in Y),\qquad H\le\ell\le h/R,\quad h\le K_C X.$$

Take two starts $N\le N'$ in an interval of length $W(h)=h/[100(e+1)\log(4X^2)]$, and put $d=N'-N$. Use primes on symbols ($B',I',L',G'$ etc.) for the second representation.

First, $s(G)=s(G')$. Their difference equals $s(B')-s(B)+s(Y')-s(Y)$, since the total sums are 1 and the processed sums agree. The two cores differ in at most $(e+1)d+O_C(\sqrt X)$ elements. This follows by first comparing their intervals, using $L=eN+O_C(1)$, then accounting for edits on both sides. The right side thus has a common denominator with logarithm at most

$$((e+1)d+O_C(\sqrt X))\log(4X^2)+2Q\ell<h/2$$

for large $X$. Here $\sqrt X\log X=o(H)$ and $2Q/R<1/50$. The left side has absolute value at most $2Qe^{-h}<e^{-h/2}$. A nonzero rational with that common denominator cannot be this small. Consequently $s(B)+s(Y)=s(B')+s(Y')$ as well.

Second, the occupied starts in this interval have diameter less than $\ell$. Suppose instead $d\ge\ell$. Then (1) applies: $d\ge H$ and $d\le W(h)\ll_C X/\log X$. The two comparison intervals overlap, $L'>L$, and $0<L'-L=e d+O_C(1)<4d$ for large $X$. The lower difference is $[N,N')$ and the upper difference is $(L,L']$.

For every $p$ counted by $P$ in (1), the lower difference contains exactly one multiple $x=pu$. The upper difference contains at most one, say $y=pv$. In the case of two multiples, $0<u<v<p$ since $x<y\le L'<p^2$. Thus $1/u-1/v$ is nonzero modulo $p$. If only $x$ occurs, $1/u$ is nonzero modulo $p$. Equivalently, the reduced denominator of $s(I)-s(I')$ is divisible by $p$: multiply the difference by $p$ and reduce modulo $p$. All other terms have denominators coprime to $p$ after the overlapping intervals cancel. [Lean check of the integer noncancellation step](Endpoint.lean)

Since $s(B)+s(Y)=s(B')+s(Y')$, this prime must divide an element of $I\triangle B$, $I'\triangle B'$, $Y$, or $Y'$. Otherwise the identity expresses $s(I)-s(I')$ as a sum of fractions with denominators coprime to $p$. Taking the product of distinct such primes gives

$$\log P\le O_C(\sqrt X\log X)+2Q\ell=O_C(d).$$

This contradicts the uniform lower bound $\log P/d\to\infty$. This is the replacement for (D6)–(D8) in the earlier proof.

## 4. Count the starts

For completeness, use the grouping argument from §8.3 of tienxion's note. Label a tail height $\log a<H$ by $-1$. Otherwise give it label $j\ge0$ when $R^jH\le\log a<R^{j+1}H$. There are $O_C(\log X)$ labels. Fix a multiset of at most $Q$ labels. There are $O_C((\log X)^Q)$ choices.

Include the base label $-1$ even if empty. Group consecutive occupied labels into components. The bottom component has all heights below $R^QH$. At least one other component exists because some height is $\gg_C X$. For a nonbottom component let $h$ be its lower endpoint. Its upper endpoint is at most $R^Q h$. Let $\ell$ be the upper endpoint of the next lower component, using $H$ for the base alone. There is an empty bin between components, so $H\le\ell\le h/R$.

Process components from the highest down. At the top $h\gg_C X$, so $O_C(\log X)$ intervals of width $W(h)$ cover $[X,2X]$. Section 3 fixes the top component's reciprocal sum in each occupied interval, and puts its starts in an interval of length at most $\ell$. For each subsequent component its upper endpoint is the preceding value of $\ell$, hence its parent's occupied interval has length at most $R^Qh$. Cover it by $O_C(\log X)$ intervals of width $W(h)$. Within each, take the higher components as $Z$, the current one as $G$, and all lower ones as $Y$. Their hypotheses in §3 hold within that parent, which fixes the next component's sum and reduces the diameter again.

There are at most $Q$ stages. Each label multiset leaves $O_C((\log X)^Q)$ final intervals of length $O_C(H)$. Summing over label multisets bounds the dyadic count by $O_C(\sqrt X(\log X)^{2Q+2})$. Summing the dyadic bounds proves the claim.

**Remaining question.** This still permits infinitely many isolated exceptional starts. The comparison uses two nearby starts and gives no contradiction from a single one. The square-root scale in this proof comes from bounding the number of edits between a short representation and its consecutive comparison interval.

**Checks.** Lean 4.33.1 verified the finite binomial lower bound, the bound by the product of its large prime divisors and the contributions of small primes, the fact that each prime divisor hits the original interval, and the integer noncancellation step when a prime occurs on both sides. A separate exact arithmetic check tested 72 finite pairs of intervals, including 408 cases where a prime occurred on both sides. Dropping the size condition can make the assertion false: the factor 5 disappears from the denominator of the difference between 1/5 and 1/30. The analytical estimates and the grouping argument have a written proof and await independent review. [Lean source](Endpoint.lean) · [Finite check](check_endpoints.py)
