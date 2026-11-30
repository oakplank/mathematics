# A strict ordinary upper-density gap in Erdős Problem 396

Jacob Branch (@oakplank), with proof development and checks by Codex. Research preprint.

Write $B(n)=\binom{2n}{n}$ and, for every integer $k\ge0$, let

$$E_k=\{n>k:n(n-1)\cdots(n-k)\mid B(n)\}.$$

Use ordinary upper density $\overline d(S)=\limsup_{x\to\infty}x^{-1}|S\cap[1,x]|$. Ford and Konyagin proved that $E_0$ has natural density $c_1>0$, estimated numerically as $0.11424$. We prove that some absolute $\eta>0$ satisfies

$$\overline d(E_k)\le c_1-\eta\qquad(k\ge1).\tag{1}$$

In addition, for each $0<\gamma<(\log 2)/25$,

$$\overline d(E_k)\ll_\gamma k^{-\gamma}\qquad(k\ge1).\tag{2}$$

The estimate in (2) specializes a known short-interval argument for smooth numbers. The step that gives (1) is to use long intervals to bound the frequency of an adjacent pair in $E_0$.

Erdős and Graham ask whether $E_k$ is nonempty for every $k$. These upper bounds leave that question open. In April 2026 Nat Sothanaphan explicitly identified the strict ordinary upper-density inequality as a secondary question. Justin Dehorty then gave a strict upper bound in logarithmic density using two-point results on smooth numbers. Our proof addresses the ordinary upper density and uses no assumption that $E_k$ has a natural density. [Original problem](https://www.erdosproblems.com/396) · [Sothanaphan's question](https://www.erdosproblems.com/forum/thread/396#post-5259) · [Dehorty's logarithmic bound](https://www.erdosproblems.com/forum/thread/396#post-5278) · [Ford and Konyagin, Theorem 1 and Table 1](https://ford126.web.illinois.edu/wwwpapers/binomial.pdf)

## Adjacent elements of the one-factor set

Put $A=E_0$. The sets $E_1$ and $A\cap(A+1)$ differ by a set of natural density zero. Indeed,

$$\frac{B(n)}{B(n-1)}=\frac{2(2n-1)}n.$$

For every odd prime $p\mid n-1$, the $p$-adic valuations of the two binomial coefficients agree. For $2\mid n-1$, $n$ is odd, so the valuation increases by exactly one from $B(n-1)$ to $B(n)$. Since $n$ and $n-1$ are coprime, every adjacent pair $n-1,n\in A$ yields $n\in E_1$. Any discrepancy in the other direction requires $m=n-1$ to satisfy $v_2(m)>v_2(B(m))=s_2(m)$, where $s_2$ is the binary digit sum. The equality follows from Legendre's formula.

The last inequality holds on a set of density zero. For each fixed $L$, the integers with $s_2(m)<L$ have density zero: below $2^J$ there are at most $\sum_{j<L}\binom Jj$ such integers. The integers with $v_2(m)\ge L$ have density $2^{-L}$. Taking $L\to\infty$ proves the assertion. Pomerance used the corresponding shift comparison in studying single-factor divisibilities. [Pomerance, *Divisors of the Middle Binomial Coefficient*](https://doi.org/10.4169/amer.math.monthly.122.7.636)

## Long runs have small ordinary upper density

A positive integer is $y$-smooth if all its prime factors are at most $y$. If $p\mid n$ and $p>\sqrt{2n}$, then the units digit of $n$ in base $p$ is zero and the quotient $n/p$ is smaller than $p/2$. Therefore adding $n+n$ gives no carry in this base. Kummer's theorem gives $p\nmid B(n)$. In particular, $n\in A$ implies $n$ is $\sqrt{2n}$-smooth. This is Pomerance's observation.

The same obstruction applies to an entire window for $n\in E_k$. Assume $n$ is sufficiently large compared to fixed $k$. If $p>\sqrt{2n}$ divides $n-i$ for $0\le i\le k$, the units digit of $n$ is $i<p/2$ and the quotient $\lfloor n/p\rfloor<p/2$. There is no carry. Thus $n-k,\ldots,n$ are all $\sqrt{2n}$-smooth.

Theorem 1.1 of the 1 May 2026 manuscript on Problem 1201 states that for fixed $0<\alpha<1$, the ordinary upper density of left endpoints $x$ for which $x,\ldots,x+H-1$ are all $x^\alpha$-smooth tends to zero as $H\to\infty$. Its Section 8 derives a power bound in $H$ from the Matomäki–Radziwiłł theorem, stated there as Theorem 8.1. This already gives the long-run estimate needed for (1). Write $R_H=\{n:n,n-1,\ldots,n-H+1\in A\}$. Take $\alpha=3/4$ and $x=n-H+1$. For fixed $H$ and all sufficiently large $x$, every element of this run is $\sqrt{2(x+H-1)}$-smooth and $\sqrt{2(x+H-1)}\le x^{3/4}$. Translation by $H-1$ preserves upper density, so $\overline d(R_H)\to0$. The adjacent-pair count in the next section then proves (1). We give the quantitative specialization at the square-root cutoff for (2) below. [*The large-prime-divisor route to Erdős Problem #1201*, Theorem 1.1 and §8](https://www.ulam.ai/research/erdos1201-lpd.pdf)

Fix a large integer $h$ and consider integer left endpoints $x\in[X,2X]$ for which $x,\ldots,x+h$ are all $\sqrt{2(x+h)}$-smooth. For $X$ sufficiently large in terms of $h$, they are all $y$-smooth for $y=\sqrt{5X}$. Apply Theorem 1 of Matomäki and Radziwiłł to the multiplicative function $f_X(m)=\mathbf 1_{m\text{ is }y\text{-smooth}}$. Their theorem is uniform in this choice of function. [Matomäki and Radziwiłł, *Multiplicative functions in short intervals*, Theorem 1](https://annals.math.princeton.edu/wp-content/uploads/annals-v183-n3-p06-p.pdf)

The long mean of $f_X$ on $[X,2X]$ is $1-\log2+o(1)$. Here this needs only Mertens' estimate for the reciprocal sum of primes and $\pi(2X)=O(X/\log X)$. Indeed an integer in the interval has at most one prime factor $p>y$. Counting its possible multiples gives the number of nonsmooth integers as $X\sum_{y<p\le2X}1/p+O(\pi(2X))=(\log2+o(1))X$.

On an interval of length $h$ whose integers are all smooth, the short mean of $f_X$ is $1+O(1/h)$, under either endpoint convention. Fix $0<\delta<\log 2$. For all sufficiently large $h$ the gap exceeds $\delta+C'\log\log h/\log h$ once $X$ is large. The cited theorem therefore bounds the number of these left endpoints in $[X,2X]$ by

$$C X\left(\frac{(\log h)^{1/3}}{\delta^2 h^{\delta/25}}+\frac{1}{\delta^2(\log X)^{1/50}}\right),\tag{3}$$

with absolute constants $C,C'$. Fix $h$ first. To get the same limiting upper proportion on $[1,X]$, sum over successive halves of $X$ and discard the bounded initial range. For $E_k$, use $h=k$ and translate the left endpoints by $k$. Given $\gamma<(\log 2)/25$, choose $25\gamma<\delta<\log2$ and absorb $(\log k)^{1/3}$ into the margin in the exponent. This proves (2).

## The strict gap already holds for two consecutive factors

Let $D=\{n\in A:n-1\notin A\}$. Apart from the first $H$ integers,

$$A\ \subseteq\ R_H\ \cup\ \bigcup_{j=0}^{H-2}(D+j).$$

If $n\in A$ ends a run shorter than $H$, that run began at one of the last $H-1$ positions. Count this inclusion up to $X$. Since a fixed finite shift changes the count of $D$ by at most $O(H)$, it gives

$$\underline d(D)\ \ge\ \frac{c_1-\overline d(R_H)}{H-1}.$$

Choose one fixed $H$ large enough that $\overline d(R_H)<c_1/2$. Then $\underline d(D)\ge c_1/(2(H-1))>0$. Since $A$ has natural density $c_1$, the set $A\cap(A+1)=A\setminus D$ has upper density at most $c_1-c_1/(2(H-1))$. The density-zero comparison with $E_1$ gives (1) for $k=1$. Every $E_k$ with $k\ge1$ is contained in $E_1$, completing the proof.
