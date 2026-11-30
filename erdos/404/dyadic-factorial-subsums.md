# A power bound for the density of binary factorial subsums

Let $E=\{\sum_{n\ge1}\varepsilon_n n!:\varepsilon_n\in\{0,1\}\}\subseteq\mathbb Z_2$. For each $k\ge1$ let $R_k$ be the fraction of the $2^k$ residue classes represented by $E$. The image consists exactly of the finite subsums modulo $2^k$, since all sufficiently late terms vanish. Let $\mu$ denote the law of the series for independent fair bits, and let
$$
C_k=2^k\sum_{a\bmod 2^k}\mu(a+2^k\mathbb Z_2)^2.
$$

**Theorem.** $R_k=O(k^{-1/48})$ and $C_k\gg k^{1/48}$. In particular $E$ has Haar measure zero and $\mu$ is singular. All estimates hold uniformly if each $n!$ is multiplied by an arbitrary odd 2-adic unit. The conclusions also hold for every fixed starting index, including after normalizing the starting factorial to a unit, with constants allowed to depend on that index.

Durfee's Conjecture 11.44 predicts that $C_k$ diverges at two with a larger exponent. The bounds here prove divergence for the actual factorials. They concern all target residues at a fixed starting index. Durfee's earlier nullity theorem concerns the set of starting parameters admitting a zero. Specifying whether an individual target such as $-a!$ lies in a factorial tail, as required in Erdős #404, remains open. [Durfee, §§10.1 and 11.4, fixed revision](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/note.md) · [Erdős problem 404](https://www.erdosproblems.com/forum/thread/404?order=oldest)

Durfee's alternate public branch also treats these achievement sets. It proves the pure-type dichotomy for the fair-coin law, which permits either an absolutely continuous or a singular law. The support bound above implies the singular alternative at two. The exponent $1/80$ in that branch's Theorem 11.7 concerns the separate question of starting indices. [Alternate branch, fixed revision](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/note.md)

## A local obstruction to uniformity

Write $\lambda$ for Haar probability on $\mathbb Z_2$. On a residue ball at depth $b$ let $D_b=2^b\mu(a+2^b\mathbb Z_2)$. These nonnegative random variables have mean one under $\lambda$. The average of $D_{b+s}$ on the $2^s$ descendants of a ball is exactly $D_b$. In particular, for any concave function $F$ the expectation of $F(D_b)$ is nonincreasing with $b$.

Fix an even $n$ and a window length $s\ge3$. Write $h=s_2(n)$ for the binary digit sum and $b=v_2(n!)=n-h$. All factorials from $n!$ onward vanish modulo $2^b$. There are $2^{n-1}$ equiprobable prefixes from $1!,\ldots,(n-1)!$. On a parent ball $B$ hit by $M$ prefixes, its density is
$$
d=D_b|_B=2^{1-h}M.
$$
After subtracting a representative of $B$ and dividing by $2^b$, each matching prefix gives a shift $c_i\bmod 2^s$. The consecutive tail coefficients in these coordinates are $w_j=(n+j)!/2^b$ for $j\ge0$. The distribution on these $2^s$ descendants is proportional to the sum of $M$ translates of the distribution of $\sum_{j\ge0}\varepsilon_j w_j\bmod 2^s$.

Put $L=L_n(s)=\min\{j:v_2(w_j)\ge s\}$. For each positive integer $t\le s$, the Fourier coefficient of this tail at the primitive character of order $2^t$ is
$$
\prod_{j=0}^{L-1}\frac{1+\exp(2\pi i w_j/2^t)}2.
$$
It vanishes precisely when $t-1=v_2(w_j)$ for some $j$. Call a $t$ without such a $j$ *missing*, and denote their number by $m$. If every child has the same density, the polynomial $P(z)=\sum_{i=1}^M z^{c_i}$, with exponents in $[0,2^s)$, vanishes at a primitive $2^t$-th root for every missing $t$. Each such cyclotomic polynomial divides $P$ over $\mathbb Z$, as does their product. Evaluating at $z=1$ gives $2^m\mid M$, since $\Phi_{2^t}(1)=2$. This divisibility is sharp for freely chosen shifts. The $2^m$ subset sums of the numbers $2^{t-1}$ for the missing $t$ supply the missing factors and make the convolution uniform.

The valuation on each pair $(2i)!,(2i+1)!$ is the same, and rises strictly from one pair to the next. Since $n$ is even, $L$ is even and $m=s-L/2$. Put $L_0=\min\{j:v_2(j!)\ge s\}$. The identity $(n+j)!/n!=j!\binom{n+j}{j}$ gives $L\le L_0$. Legendre's formula gives $s\le L_0=s+O(\log(s+2))$, as $v_2(j!)=j-s_2(j)\ge j-1-\log_2 j$.

Every matching prefix extended through its $L$ tail bits has probability $2^{-(n-1+L)}$. Hence its contribution to a child density is $2^{1-h+s-L}$. Set $q=2^{1-h+s-L_0}$. The parent density and every child density are integer multiples of $q$, including when $L<s$. If $0<M<2^m$, the children cannot all have the same density, so at least one child has density at most $d-q$. Only the valuations of the factorial coefficients entered the argument. Multiplying each coefficient by an arbitrary odd unit preserves it.

## Accumulate the loss over separated scales

Fix an integer $T$ tending to infinity. Put $K=2^T$, $h=3T$, $s=8T+\lceil\sqrt T\rceil$, and $d_0=\lceil\log_2(2s)\rceil$. Use all $n$ satisfying
$$
1\le n<2^{48T},\qquad 2^{d_0}\mid n,\qquad s_2(n)=3T.
$$
For large $T$ their number is $H=\binom{48T-d_0}{3T}$. Successive $n$ differ by at least $2s$, and $b=n-h$. The largest selected $n$ is at most $2^{48T}-2^{d_0}$. Thus the depth intervals $[b,b+s]$ are disjoint and lie below $k=2^{48T}$. The local lemma applies whenever $0<d\le K$, since $M=2^{h-1}d\le2^{4T-1}$ and $m\ge s-L_0/2=4T+\sqrt T/2-O(\log T)>4T-1$.

Use the nonnegative concave function
$$
F(x)=\begin{cases} x-x^2/(4K),&0\le x\le 2K,\\ K,&x\ge 2K.\end{cases}
$$
It satisfies $F(x)\le x$. At any parent with $0<d\le K$, a deficient child with density $z\le d-q$ gives a gap of at least $q^2/(4K)$ between $F(z)$ and its tangent-line upper bound $F(d)+F'(d)(z-d)$. Every other child has nonnegative tangent gap. Average over the children to see that a parent satisfying $0<d\le K$ loses at least $2^{-s}q^2/(4K)$ in the conditional expectation of $F$.

Suppose $R_k>2/K$. At every depth $b\le k$, a fraction at least $R_k$ of balls have $D_b>0$, since the projection of every represented class is represented. Markov's inequality gives $\lambda(D_b>K)\le1/K$. Thus at each selected $b$ the parents with $0<d\le K$ occupy more than $1/K$ of the space. Summing the loss over the disjoint windows and using monotonicity between windows gives
$$
1\ge \mathbb E_\lambda F(D_0)-\mathbb E_\lambda F(D_k)
\ \ge H\,2^{-s}q^2/(4K^2).
$$
This inequality fails for all sufficiently large $T$. Indeed Stirling's formula gives
$$
T^{-1}\log_2 H\longrightarrow48 H_2(1/16)>16,
$$
where $H_2(x)=-x\log_2x-(1-x)\log_2(1-x)$. The strict inequality is equivalent to $16^{48}>2^{16}15^{45}$, an exact integer comparison. The other factor on the right is $2^{-16T+o(T)}$, since $s=8T+o(T)$, $q=2^{-3T+o(T)}$, and $K=2^T$. We conclude $R_{2^{48T}}\le2^{1-T}$. Monotonicity of $R_k$ gives $R_k=O(k^{-1/48})$ at every depth.

The set $E$ is compact by continuity of the coding map from the compact product of binary choices, so $\lambda(E)=\lim_k R_k=0$. Cauchy–Schwarz gives $C_k\ge 1/R_k$. For a fixed starting index $N$, the unnormalized tail support is contained in $E$; division by $2^{v_2(N!)}$ rescales its occupied proportions by a fixed factor and shifts the depth by a fixed integer. The same conclusions follow for every such tail.

**Choice of exponent.** More generally the argument yields $R_k=O_\kappa(k^{-\kappa})$ for every $0<\kappa<\tfrac14\log_2(17/16)$. To see this, set $k=2^r$, $h=\lfloor\theta r\rfloor$, $K=2^{\kappa r}$ and $s=\lceil 2(h+\kappa r)+\sqrt r\rceil$. The preceding calculation gives $\log_2 H=rH_2(\theta)+o(r)$ and $\log_2(2^{-s}q^2/(4K^2))=-4(\theta+\kappa)r+o(r)$. Taking $\theta=1/17$ gives $H_2(\theta)-4\theta=\log_2(17/16)$. For the stated strict range the loss again exceeds one. No endpoint estimate follows from this argument.

## Finite checks and scope

[Run the exact checks](check_dyadic_subsums.py) with Python 3. The script compares direct enumeration and residue counting at small depths. At depth 16 it finds 27,736 represented classes out of 65,536 and $C_{16}=12543/4096$, which matches Durfee's published 3.0623 after rounding. At the five pairs $(n,s)=(4,4),(6,6),(8,8),(12,7),(14,5)$, it checks the divisibility implication and the size of each nonzero density gap for every occupied parent. It also adds exactly the $2^m$ shifts above and checks that the resulting distribution is uniform. The examples include $L<s$, $L=s$, and $L>s$.

The argument at powers of two alone gives a qualitative obstruction. The power bound uses the many additional indices of prescribed binary digit sum. The critical feature at two is the equality between one fair binary choice per index and the mean number of valuation digits accumulated per index. The odd-prime branch of Conjecture 11.44 and the existence of an infinite zero in Erdős #404 remain open.
