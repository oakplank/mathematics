# Nearly shortest Egyptian fractions with a ceiling on the denominators

Jacob Branch directed the investigation. OpenAI Codex developed the construction. Research preprint, 28 November 2026.

Let $k(N,H)$ be the least number of distinct integers in $[N,\exp H]$ whose reciprocals sum to one. Set $k(N,H)=+\infty$ if no such set exists. Put $D(N,H)=k(N,H)-(e-1)N$. All logarithms are natural.

**Theorem.** There are absolute constants $A,C$ such that for all sufficiently large integers $N$ and $A\log N\le H\le N$,
$$
 D(N,H)\le C(1+N/H)\log(2+H).
$$
In particular, for every fixed $0<\alpha<1$,
$$
 (e-o(1))N^{1-\alpha}\ \le\ D(N,N^\alpha)\
 \ll_\alpha N^{1-\alpha}\log N.
$$
Consequently $\log D(N,N^\alpha)/\log N\to1-\alpha$. The lower inequality is tienxion’s Corollary 1.2. The upper inequality below holds at every sufficiently large cutoff. The remaining factor of order $\log N$ leaves the leading constant open. [Earlier lower bound and quadratic construction](https://github.com/tienxion/ai-erdos/blob/f617fef443d3cdd94d23243f664d4c3b4d990881/erdos295_reviewed_lower_bounds.pdf) · [Erdős Problem #295](https://www.erdosproblems.com/295)

## A size bound in the short-fraction construction

There is an absolute $B\ge2$ such that, for all integers $0<a<b$, the rational number $a/b$ is a sum of at most $B\log(2+\log b)$ unit fractions whose denominators are at most $B b^B$. Repetitions are allowed here.

This follows by keeping the sizes in Bloom and van Doorn’s proof. We include the details because a length bound alone does not imply a useful size bound. In their Lemma 7, for $a\le\sqrt b$, an auxiliary integer $S=P(y)^2<\sqrt b$ is a multiple of every digit numerator $uv$. Their proof of Lemma 6 chooses digit denominators $w$ from identities $pw=u_1v_1+u_2v_2+1$, so $w\le 2S+1$. The extra unit for even digits has denominator 1. The finitely many small digits can use fixed representations with bounded denominators. Write $U$ for their integer base, decreasing it to $b$ if necessary, and take $k$ least with $U^k\ge b$. Then $U^k\le b^2$ and $k=O(\log(2+\log b))$. Their expansion has denominators at most $w b S U^k\ll b^4$ and at most $20k$ terms. For general $a<b$, their greedy reduction stops with zero or with unreduced denominator $b'\le b^4$ and numerator at most $\sqrt{b'}$. It uses $O(\log(2+\log b))$ terms of denominator at most $b^4$. The small-numerator bound now gives a largest denominator $O(b^{16})$. Enlarging $B$ covers small $b$. We use this construction before its final step that makes denominators distinct. [Bloom and van Doorn, Lemmas 6–7 and proof of Theorem 1](https://arxiv.org/html/2611.33241v1#S2.SS2)

## Splitting the harmonic remainder

Let $m$ be the least integer for which $\sum_{n=N}^m 1/n\ge1$, and put $P=m-1$. Integral comparison gives $m=eN+O(1)$. In fact $\log((m+1)/N)\le\sum_{n=N}^m1/n\le\log(m/(N-1))$, and the same bounds hold at $m-1$. Keep the prefix $N,\ldots,P-1$. For the missing mass $r=1-\sum_{n=N}^{P-1}1/n$, minimality gives
$$
 1<Pr=1+P\left(1-\sum_{n=N}^{m-1}\frac1n\right)
 \le 1+\frac Pm<2.
$$
Write $Pr=u/v$ in lowest terms. Since $v$ divides $\operatorname{lcm}(1,\ldots,P)$, each maximal prime power in $v$ is at most $P$. The classical Chebyshev bound for the logarithm of this least common multiple gives $\log v=O(N)$.

Put $h=H/(4B)$, increasing $A$ so that $h\ge2\log P$. Group the maximal prime powers of $v$ into products $b_1,\ldots,b_J$ of size at most $\exp h$. Fill each group until its next factor would exceed that limit. Every group except the last has logarithm at least $h-\log P\ge h/2$. Thus $J\le1+2\log(v)/h$. The $b_i$ are pairwise coprime, exceed 1, and have product $v$. The strict inequalities $1<u/v<2$ imply $v>1$.

Let $T=\lceil B J\log(2+h)\rceil$. Take $L=2^s$ to be the least power of two at least $\max(2,T,J)$. For each $i$, choose the least nonnegative residue
$$
 t_i\equiv Lu\,(v/b_i)^{-1}\pmod {b_i}.
$$
For each $i$, reduction modulo $b_i$ kills every term except its own in $\sum_j t_j v/b_j$. Thus $v$ divides $Lu-\sum_j t_j v/b_j$. Equivalently,
$$
 d=L\,u/v-\sum_i t_i/b_i
$$
is an integer. Since $0\le \sum_i t_i/b_i<J\le L$ and $1<u/v<2$, we have $0<d<2L$. We need no inverse of $L$, even if $v$ is even.

Expand $d/L$ in binary, using at most $s+1$ distinct denominators from $\{2^j:0\le j\le s\}$. Expand each nonzero $t_i/b_i$ by the short-fraction construction and multiply each resulting denominator by $L$. Together the two parts sum to $u/v$. The second part has at most $T$ terms, each of denominator at most $LB\exp(Bh)$.

## Removing repetitions without increasing any denominator

In each odd-part class, write the denominators as $a2^j$ with $a$ odd. Two copies at $j\ge1$ can be replaced by one copy at $j-1$. For $a>1$, all initial terms of this class came from the second part, so their sum multiplied by $a$ is at most $T/L\le1$. For $a=1$, the class sum is at most $u/v<2$. These invariant bounds rule out two copies at $j=0$ in every class. Each replacement reduces the number of terms and the larger denominator. At termination all denominators are distinct.

Finally multiply these denominators by $P$. They now supply exactly $r$ and are all at least $P$, so they are disjoint from the prefix. Their number is at most $T+s+1=O((1+N/H)\log(2+H))$. Their largest denominator is at most $PLB\exp(Bh)$. Here $T=O(N)$, $L=O(N)$, and $Bh=H/4$. Increasing the absolute constant $A$ ensures $\log(PLB)\le3H/4$. Thus every denominator is at most $\exp H$. The prefix has $P-N=(e-1)N+O(1)$ terms. This proves the theorem.

At $H=N$ the same construction gives $O(\log N)$ excess with largest denominator at most $\exp N$. In the unrestricted problem it remains open whether the minimum excess tends to infinity at every cutoff. The argument here uses the ceiling in its lower bound.

For $H\ge A\log N$, tienxion’s earlier quadratic construction also fits under the ceiling. One can therefore take the smaller of $O(N/\log N)$ and our bound. For each fixed $0<\alpha<1$, our upper bound improves the earlier construction at $H=N^\alpha$.

## Checks

A separate Codex reviewer checked the use of Lemmas 6–7 against the original paper, the positivity of the integer correction, the odd-part argument and the ceiling. Lean verified the entire carry step within one odd-part class, including distinctness, the length bound and the size bound. The other parts of the theorem have a written proof. An exact Python check used a slower binary construction for each factor. Across 306 tests it checked the sums and sorted, distinct denominators, including 32,877 actual carries. That test exercises the assembly step. The asymptotic length estimate uses the paper’s construction. A targeted literature search found the cited lower bound and quadratic construction. Priority for the upper bound remains unconfirmed. [Lean proof](CappedCarry.lean) · [Exact check](check_capped_excess.py)
