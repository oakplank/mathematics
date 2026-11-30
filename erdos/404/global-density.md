# A one-tenth power bound for Erdős problem 404 at two

Jacob Branch (@oakplank) with Codex. Research preprint, 29 November 2026.

For a positive integer $a$, let $f(a,2)$ be the supremum of the integers $k$ such that $2^k$ divides a finite sum of distinct factorials whose smallest term is $a!$. Let $\delta_G$ be the natural density of the starting indices $a$ for which $f(a,2)-v_2(a!)\ge G$.

**Theorem.** For every integer $G\ge1$, $\delta_G\le C G^{-1/10}$ for an absolute constant $C$.

Durfee's alternate October draft proves $\delta_G\le2^{1/80}G^{-1/80}$ for $G\ge2^{3072}$ and asks for a larger exponent. The theorem above gives an exponent eight times as large. A subsequent count of roots of the prefix polynomials strengthens this bound to $O(G^{-5/32})$. Durfee's bound has explicit constants. The proofs here are asymptotic and use no numerical certificate. His main-branch estimate with exponent $0.227$ applies outside $14+16\mathbb Z_2$. The new global estimates include that class. The conjectured exponent is near one. Whether there exists a positive integer $a$ with $f(a,2)=\infty$ remains open. [Stronger bound](weighted-roots.md) · [Alternate draft, Theorem 11.7](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/note.md#L1973-L1982) · [Question on improving the exponent](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/note.md#L2153) · [Main draft, Corollary 11.30](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/note.md) · [Erdős #404](https://www.erdosproblems.com/forum/thread/404?order=oldest)

## Remove a factor shared by every witness

Write $v=v_2$, including $v(0)=\infty$. Use Haar probability on $\mathbb Z_2$, so each class modulo $2^b$ has probability $2^{-b}$. Put $\pi_0=1$ and $\pi_i(X)=\prod_{l=1}^i(X+l)$. A word is a polynomial $F=1+\sum_{i\ge1}e_i\pi_i$ with finitely many binary coefficients $e_i$. Prefixes of length $n$ use indices below $n$. A shorter word is padded with zeros.

At a positive integer $a$, dividing the factorial sum by $a!$ gives exactly $F(a)$. Since $v(\pi_i(x))\ge v(i!)$ for all $x$, only finitely many bits matter modulo $2^G$. The set of $x$ with a word satisfying $v(F(x))\ge G$ is a union of classes modulo $2^G$, and its Haar probability equals $\delta_G$. For $G\ge1$ each such $x$ is even and $e_1=1$, by reduction modulo two. Thus
$$
F(X)=(X+2)Q(X),\qquad Q(X)=1+\sum_{i\ge2}e_i B_i(X),\qquad
B_i(X)=\prod_{\substack{1\le l\le i\\l\ne2}}(X+l).
$$
Write $Q_n$ for its length-$n$ prefix. Every reduced word has $Q(-4)\in\{-2,1,4\}$ by direct evaluation of the two optional terms $i=2,3$. For even $x$ with $8\mid Q(x)$ and $4\mid Q'(x)$, Taylor expansion at $x$ with increment $-4-x$ gives
$$v(Q''(x))=1.$$
Indeed, the constant and linear terms are divisible by eight, as are all terms of degree at least three. The quadratic coefficient $Q''(x)/2$ must be odd or $8$ would divide $Q(-4)$.

For an integer polynomial $P$, write $P^{[r]}(x)$ for the coefficient of $h^r$ in $P(x+h)$. For $0\le r\le2$ and $i\ge2$,
$$
v(B_i^{[r]}(x))\ge i-s_2(i)-(r+1)\lfloor\log_2 i\rfloor,
\tag{1}
$$
where $s_2(i)$ counts the ones in the binary expansion. Each product in this coefficient omits $r+1$ of the original factors, including $X+2$. For each $1\le d\le\lfloor\log_2 i\rfloor$, at least $\lfloor i/2^d\rfloor-(r+1)$ remaining factors are divisible by $2^d$. Sum over $d$ and apply Legendre's formula. This estimate is uniform in $x$.

## Words with small first derivative valuation

Set $K=\lfloor\log_2G\rfloor$, $H=\lfloor13K/64\rfloor$ and $p=4K+32$. We may take $K$ sufficiently large. Let $a=x\bmod 2^K$ in $[0,2^K)$, $j=v(x+2)$, and $n=2^K-a$. Discard the classes with $n<p$, of total measure at most $p2^{-K}$. This also discards the class $a=2^K-2$. On the remaining even classes $j=v(a+2)<K$ is fixed. Write
$$ t=n-1+s_2(a)-j.$$
Every $B_i(x)$ with $i\ge n$ is divisible by $2^t$. To see this, $\pi_n(a)=(2^K)!/a!$ has valuation $n-1+s_2(a)$. At $x$ the first $n-1$ factors have the same valuations as at $a$, and the last factor has valuation at least $K$. Division by $x+2$ subtracts $j$. We have $t\le G-j$ since $s_2(a)\le a$. Thus a witness with $v(F(x))\ge G$ satisfies $v(Q_n(x))\ge t$.

Suppose this witness has $v(Q'(x))\le H$. By (1), all terms after its length-$p$ prefix $P$ and their first derivatives vanish modulo $2^{K+H}$ for large $K$. Hence $v(P(x))\ge K+H$ and $v(P'(x))=\lambda\le H$. Strong Hensel lifting gives a root of $P$ congruent to $x$ modulo $2^K$: if $P(x)\ne0$, the distance has valuation $v(P(x))-\lambda\ge K$ and $v(P(x))>2\lambda$. A prefix is a nonzero polynomial since its value at zero is positive. It has at most $p$ roots. If $W_a$ counts prefixes having a root in class $a$, then $\sum_a W_a\le p2^p$.

Each prefix has $2^{n-p}$ extensions to length $n$. For each extension, either it has derivative valuation greater than $H$ throughout class $a$, or its derivative has a fixed valuation $\lambda\le H$ there. In the latter case Taylor's formula gives
$$v(Q_n(y)-Q_n(z))=v(y-z)+\lambda\qquad(y\ne z,\ y,z\equiv a\bmod 2^K).$$
Indeed the linear term has strictly smaller valuation than the other terms. Thus the points where $v(Q_n)\ge t$ occupy at most one class modulo $2^{t-\lambda}$, of measure at most $2^{H-t}$. Here $t-H>K$ since $n\ge p$, and (1) transfers the full word's derivative condition to $Q_n$.

Keep the classes with $s_2(a)-j\ge5K/16$. On these classes summing the count just obtained gives at most
$$\sum_a W_a 2^{n-p}2^{H-t}\le 2p\,2^{H-5K/16}.$$
To bound the other classes, fix $1\le j<K$. Their first $j+1$ low bits are fixed and contain $j-1$ ones, since $a\equiv 2^j-2\bmod 2^{j+1}$. The others are fair independent bits under uniform $a$. Consequently
$$
\mathbb E\big[\mathbf1_{\{a\ {\rm even},\ j<K\}}\,2^{j-s_2(a)}\big]
=\sum_{j=1}^{K-1}2^{-j}(3/4)^{K-j-1}
\ \le 4(3/4)^K.
$$
Here the expectation omits $a=2^K-2$. Markov's inequality bounds the low digit-sum event by $4\,2^{5K/16}(3/4)^K$. Altogether the low derivative branch is
$$
O\big(p2^{-K}+p2^{-7K/64}+2^{-(\log_2(4/3)-5/16)K}\big).
\tag{2}
$$

## Words with large first derivative valuation

Put $D=H$ and $L=12\lceil\log_2(D+2)\rceil$. Define $M(x)=\max_{1\le i\le D}v(x+i)$. The set where $M>D/2$ has probability at most $D2^{-\lfloor D/2\rfloor-1}$. On $\Omega_m=\{M=m\}$ with $m\le D/2$, write $V_i=v(\pi_i(x))$, $U_i=V_i-j=v(B_i(x))$ for $i\ge2$. These valuations through $D$, as well as $j$, are fixed modulo $2^{m+1}$. For $i\le D$,
$$V_i\le i+m,$$
since there are at most $i/2^d+1$ multiples of $2^d$ at each level $1\le d\le m$.

Fix $m$. For each length $n$ used below set $t_n=n-L$, $d_n=t_n-1$. At length $n$ call a prefix $P$ admissible at $x$ if
$$v(P(x))\ge U_n,\qquad v(P'(x))\ge t_n,\qquad v(P''(x))=1.$$
The lengths run from $n_0=m+3L+4$ to $D$. For all large $D$ one has $n_0<D$. For $n_0\le n\le D$ the terms $B_i^{[r]}$ for $i\ge n$, $r\le2$, have valuation at least $t_n$ by (1). In detail the right side of (1) is at least $i-1-4\log_2 i$, increasing for $i\ge6$, and $L>1+4\log_2 D$. If $F$ is a witness with $v(Q'(x))>H$, it supplies an admissible prefix at every such length: $v(Q(x))\ge G-j\ge U_n$, its tail is divisible by $2^{U_n}$, and the curvature observation gives $v(Q''(x))=1$.

Membership in $\Omega_m$ is fixed on each parameter class modulo $2^{d_n}$ since $d_n>m$. If a prefix is admissible at one point of this class, it is admissible throughout. Its second derivative stays of valuation one, its first derivative changes by a multiple of $2^{t_n}$, and its value changes by a multiple of $2^{2t_n-2}$. Indeed, for $h$ with $v(h)\ge d_n$, the linear and quadratic terms in $P(x+h)-P(x)$ are divisible by $2^{t_n+d_n}$ and $2^{2d_n}$ respectively. We have $U_n\le n+m\le2t_n-2$.

Starting at $n_0$, take the next length
$$N=\min(D,\,2n-m-2L-3).$$
Before the last step $n-(m+2L+3)$ doubles, starting at $L+1$. The number $J$ of steps is $O(\log D)$, with $2^J=O(D)$. All parameter classes are nested. Every admissible child has an admissible parent: subtracting the newly added coefficients preserves the two parent derivative conditions by (1), and each added value is divisible by $2^{U_n}$.

In a class with an admissible parent, every extension $T$ to length $N$ keeps the parent derivative conditions at coarse precision. Thus its value is fixed modulo $2^{2t_n-2}$ across the class. Since $U_N\le N+m\le2t_n-2$, whether $v(T)\ge U_N$ is decided at one representative. Among $B_n,\ldots,B_{N-1}$ there are at least $(N-n)/2-1$ distinct valuations strictly below $U_N$: a strict increase occurs at each even value of $x+i$. Taking one coefficient at each such valuation gives distinct subset sums modulo $2^{U_N}$ by the unique lowest valuation in each difference. Fixing the other bits, at most one of these subsets works. At most $2^{(N-n)/2+1}$ extensions pass the value test.

For each such extension we also need $v(T')\ge t_N$. On this parameter class Taylor's formula applied to $T'$ gives
$$v(T'(y)-T'(z))=v(y-z)+1\quad (y\ne z),$$
since $v(T'')=1$ and $d_n>1$. Therefore the successful points occupy at most one class modulo $2^{t_N-1}$. Their fraction of the parent class is at most $2^{d_n+1-t_N}=2^{-(N-n)}$. The mean number of admissible children per admissible parent is at most $2^{1-(N-n)/2}$.

At length $n_0$ the same distinct-valuation argument on the bits $2,\ldots,n_0-1$ bounds the number of admissible prefixes at any point by $2^{n_0/2+1}$. Averaging over each refinement and using heredity, the mean final count conditional on $\Omega_m$ is at most
$$2^{n_0/2+1}\,2^{J-(D-n_0)/2}=2^{1+J+n_0-D/2}.$$
Now $\Pr(\Omega_m)\le D2^{-m}$ by a union bound. This cancels the factor $2^m$ from $n_0=m+3L+4$. The factors $2^{3L}$ and $2^J$ and the number of choices of $m$ are polynomial in $D$. The probability of a large derivative valuation witness, including the discarded large $M$, is consequently
$$O\big(D^{C_0}2^{-D/2}\big) \tag{3}$$
for an absolute constant $C_0$.

## Conclusion and scope

In (2) and (3), the relevant three exponents in $K$ are $7/64$, $\log_2(4/3)-5/16$, and $13/128$. All exceed $1/10$. The middle inequality is equivalent to the integer comparison $2^{254}>3^{160}$. The strict margins absorb the polynomial factors. As $2^K\le G<2^{K+1}$, increasing the constant to cover finitely many small $G$ proves the theorem.

Durfee's work introduced the digit-sum drop, the use of bounded slopes and the count of distinct coefficient valuations. The proof here divides out the forced factor $X+2$ before measuring the slope. This gives the uniform curvature condition at large slopes. It then counts at a single stopping index in the low-slope case and refines parameter classes of depth $t_n-1$ in the high-slope case. The full argument is written above. The finite checks and formal lemmas linked in the research record cover specified parts of the proof.
