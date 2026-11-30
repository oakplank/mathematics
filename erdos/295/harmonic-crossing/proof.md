# When is the harmonic lower bound exact?

Research note, 28 November 2026. Jacob Branch directed the investigation. OpenAI Codex derived the argument.

Let $k(N)$ be the shortest length of a list of distinct integers at least $N$ whose reciprocals sum to one. Let $M$ be the least endpoint for which the reciprocals from $N$ through $M$ sum to at least one. Write $h(N)=M-N+1$. The largest $h(N)-1$ allowed fractions sum to less than one, so $k(N)\ge h(N)$.

**Theorem.** The number of cutoffs $N\le x$ satisfying $k(N)=h(N)$ is $O(\log\log\log x)$ as $x\to\infty$. For all sufficiently large cutoffs, equality holds precisely when one unit fraction completes the consecutive block $N,\ldots,M-1$.

The estimate allows infinitely many exceptional cutoffs. Higher lengths, including $h(N)+1$, remain outside its scope.

## A forced consecutive block

Integral comparison gives $M=eN+O(1)$. For an equality representation $E$, let $t$ count the missing denominators from the full block $[N,M]$. There are also $t$ inserted denominators greater than $M$. The loss from the full block is less than $1/M$. Pair each omission $h$ with an insertion $f$. The decomposition $1/h-1/f=(1/h-1/M)+(1/M-1/f)$ bounds the loss below by $t(t-1)/(2M^2)$, since the distinct nonnegative distances $M-h$ sum to at least $t(t-1)/2$. Thus $t=O(\sqrt M)$. Each insertion above $3M$ costs more than $2/(3M)$, so at most one exceeds $3M$.

For all large $N$, primes $p\in(M/2,M]$ belong to the original block, and each has only one multiple there. Among these primes $O(\sqrt M)$ can be omitted. Each inserted denominator at most $3M$ is divisible by at most one of these primes since $(M/2)^2>3M$. Thus, apart from $O(\sqrt M)$ primes, a retained prime $p$ has precisely one multiple among the denominators at most $3M$. Its factor must cancel in the sum of reciprocals: if exactly one denominator in the whole list were divisible by $p$, clearing their least common multiple would contradict the sum being an integer modulo $p$. Hence the list has one denominator $y>3M$, divisible by every such prime. The prime number theorem gives $\log y\ge (1/2+o(1))M$ because the omitted logarithms cost $O(\sqrt M\log M)$. In particular $y\ge\exp(cN)$ for a fixed $c>0$. This specialized proof recovers the needed consequence of the earlier exponential denominator estimate. [Related estimate, Corollary 1.1](https://github.com/tienxion/ai-erdos/blob/f617fef443d3cdd94d23243f664d4c3b4d990881/erdos295_reviewed_lower_bounds.pdf)

Write $S=H_{M-1}-H_{N-1}$, where $H_t=\sum_{i=1}^t1/i$. Remove $1/y$. The other fractions sum to $1-1/y\le S<1$. Hence $0<1-S\le\exp(-cN)$. If the other denominators differ from $N,\ldots,M-1$, their sum is at most $S-1/(M-1)+1/M$. This would give $1/y>1/((M-1)M)$, a contradiction. Conversely, if $1-S=1/y$ with $y$ an integer, then $1-S\le1/M$ gives $y\ge M$, so the completion attains the lower bound.

## The first convergent

Set $n=2N-1$ and $m=2M-1$. Euler–Maclaurin gives

$$
H_t=\log(t+1/2)+\gamma+\frac{1}{24(t+1/2)^2}+O(t^{-4}).
$$

This sign and the absent cubic term follow by expanding $H_t=\log t+\gamma+1/(2t)-1/(12t^2)+O(t^{-4})$. Subtracting gives $S=\log(m/n)+(m^{-2}-n^{-2})/6+O(n^{-4})$. The exponentially small deficit first gives $m/n=e+O(n^{-2})$. Substitution in the reciprocal-square correction then gives

$$
\frac mn=e+\frac{a}{n^2}+O(n^{-4}),\qquad a=\frac{e-e^{-1}}{6}\in(0,1/2).
$$

Put $g=\gcd(m,n)$. For large $N$ the error is positive and smaller than $1/(2n^2)$. By Legendre's criterion, $m/n$ in lowest terms is an upper convergent $p_r/q_r$ of $e$. With $\lambda_r=q_r^2|p_r/q_r-e|$, this gives $g^2\lambda_r=a+O(n^{-2})$. The index $r$ tends to infinity along unbounded eligible cutoffs, since $m/n\to e$. [Legendre's criterion](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/DiophantineApproximation/Basic.html#Real.exists_rat_eq_convergent)

Euler's expansion is $e=[2;1,2,1,1,4,1,1,6,1,\ldots]$, with $a_{3j-1}=2j$ for $j\ge1$. The integer part has index zero. The determinant formula gives

$$
\lambda_r^{-1}=[a_{r+1};a_{r+2},\ldots]+[0;a_r,a_{r-1},\ldots,a_1].
$$

For $r=3j-1$ the two terms tend to $2$ and $0$. For $r=3j$ they tend to $1$ and $1$. These phases yield $\lambda_r\to1/2>a$ and are impossible for large $N$. Thus $r=3j-2$. Upper convergents have odd $r$, so $j$ is odd. The recurrence for denominators gives $q_{3j-2}\ge2^{j-1}(j-1)!$ by retaining each earlier factor $2i$ at index $3i-1$. [Euler's expansion, proof by Henry Cohn](https://arxiv.org/abs/math/0601660)

## The second convergent

At $r=3j-2$, the forward term is $2j+[0;1,1,V_+]$, where $V_+=2j+2+O(1)$. The backward term is $[0;1,1,V_-]$, where $V_-=2j-2+O(1)$ for large $j$. Using $[0;1,1,V]=(V+1)/(2V+1)=1/2+1/(4V+2)$ gives

$$
\lambda_r^{-1}=2j+1+\frac{1}{4j}+O(j^{-2}).
$$

Multiply $g^2\lambda_r=a+O(n^{-2})$ by $\lambda_r^{-1}$. Since $n\ge q_{3j-2}$, the error $O(jn^{-2})$ is $O(j^{-2})$. With $J=2j+1$ the result is

$$
g^2=a\left(J+\frac{1}{4j}+O(j^{-2})\right).
$$

Put $B=1/a=6/(e-e^{-1})$. Rationality of $B$ would give a quadratic equation over the rationals for $e$, contradicting the transcendence of $e$. As $g^2\sim2aj$, the last display gives

$$
g^4\left(B-\frac{J}{g^2}\right)=\frac a2+O(j^{-1}).
$$

This positive limiting constant is smaller than $1/2$. Legendre's criterion now makes $J/g^2$ in lowest terms a lower convergent $u/v$ of $B$.

## Counting cutoffs

Set $d=\gcd(J,g^2)$, so $J=du$ and $g^2=dv$. Write $K=a/2$ and $\tau=v^2(B-u/v)>0$. Every corresponding eligible cutoff satisfies

$$
d^2\tau=K+O(1/(dv))
$$

since $j\asymp g^2=dv$. If the same convergent admitted two multipliers $d_1<d_2$ with $v$ large, then $\tau\ge K/(2d_1^2)$. Subtracting the two equations gives a left side at least $(2d_1+1)\tau\ge K/d_1$. The two errors sum to at most $2C/(d_1v)$ for a fixed $C$. This is impossible for large $v$. Bounded $v$ accounts for only finitely many eligible cutoffs because $J/g^2\to B$ along unbounded cutoffs.

For a given convergent and multiplier, $J=du$ fixes $j$, $g^2=dv$ fixes $g$, and $2N-1=gq_{3j-2}$ fixes $N$. Also $v\le g^2=O(j)$. For $N\le x$ the denominator bound $q_{3j-2}\le 2x$ gives $j=O(\log x)$. Convergent denominators grow at least as fast as the Fibonacci numbers. Hence $B$ has $O(\log\log x)$ convergents in this range. This gives the first count. The next argument improves it further.



## A gap among triples

In fact the number of eligible cutoffs $N\le x$ is $O(\log\log\log x)$. We use the fixed degree bound $|P(e)|\gg H^{-5}$ for nonzero integer polynomials of degree at most four and height $H\ge1$ (the largest absolute coefficient). This follows from Theorem 1.1 with fixed $m=4$ and sufficiently large $H$. Finitely many smaller heights can be absorbed in the constant by transcendence. [Ernvall-Hytönen, Matala-aho and Seppälä, On Mahler's transcendence measure for e](https://doi.org/10.1007/s00365-018-9429-3)

Use $s=g^2$ for an eligible cutoff. The expansion above gives $J=Bs-K/s+O(s^{-2})$, where $K=a/2$. For large $s$ this determines the integer $J$ uniquely, which determines $j$ and $N$. The multiplicity proof shows that two distinct sufficiently large eligible cutoffs give different fractions $J/s$.

Suppose three eligible sizes $s_1<s_2<s_3$ lie in $[T,RT]$, where $R=T^{1/50}$ and $T$ is sufficiently large. For each pair $i<l$ let $D_{il}=s_iJ_l-s_lJ_i$, a nonzero integer. Put $L(t)=K(t-t^{-1})$. Substitution gives

$$
D_{il}=L(s_l/s_i)+O(R/T),\qquad |D_{il}|\ll R.
$$

For $x=L(t),\,y=L(u),\,z=L(tu)$, direct expansion gives
$$
K^2 A(x,y,z)=C(x,y,z),\quad
A=(z^2-x^2-y^2)^2-4x^2y^2,\quad C=x^2y^2z^2.
$$
Indeed $z^2-x^2-y^2=xy(tu+1/(tu))$. Evaluate $A,C$ at the integer triple $(D_{12},D_{23},D_{13})$ and write their values as $A_0,C_0$. The exact triple differs in each coordinate by $O(R/T)$. The derivatives of its polynomials of degrees four and six on this box are $O(R^3)$ and $O(R^5)$. Hence $|K^2 A_0-C_0|\ll R^6/T$ and $|A_0|+|C_0|\ll R^6$. All three determinants are nonzero, so $C_0>0$.

Since $K=(e-e^{-1})/12$, the polynomial
$$
P(X)=A_0(X^2-1)^2-144C_0X^2
$$
has $|P(e)|=144 e^2|K^2 A_0-C_0|\ll R^6/T$. It is nonzero since $C_0>0$. Its height is $O(R^6)$, so the fixed degree bound gives $|P(e)|\gg R^{-30}$. Consequently $T\ll R^{36}$, contrary to $R=T^{1/50}$ for large $T$.

Thus each interval $[T,T^{51/50}]$ contains at most two sufficiently large eligible sizes. Starting at any sufficiently large fixed $T_0$ and iterating $T_{i+1}=T_i^{51/50}$ covers $s\le S$ in $O(\log\log S)$ intervals. The bound $s=O(\log x)$ from the first convergent proves the triple logarithm estimate.


## Consecutive harmonic sums and Erdős problem 314

The argument also gives a bound independent of Egyptian fraction representations. Lim and Steinerberger obtain the first convergent and the odd rescaling in §§2.4–2.5 of their work on problem 314. In §3.3 they already use square-denominator approximation to the same number $3/\sinh(1)$. They construct infinitely many errors below $N^{-2}(\log N)^{-5/4+\epsilon}$ and discuss the open lower-bound question for the first overshoot. Here the signed correction, the separation of equal rational values, and the exclusion of nearby triples give an upper count at a smaller scale. [Lim and Steinerberger](https://arxiv.org/abs/2405.11354)

**Corollary.** Fix constants $C>0$ and $\eta>0$. Among $3\le N\le x$, the number admitting an integer $L\ge N$ with
$$
\left|\sum_{i=N}^L\frac1i-1\right|
\le \frac C{N^2}\left(\frac{\log\log N}{\log N}\right)^{2+\eta}
$$
is $O_{C,\eta}(\log\log\log x)$. In particular, for each fixed $\delta>0$ the count at the threshold $N^{-2-\delta}$ satisfies this bound. Both signs of the error are covered.

It suffices to treat $0<\eta\le1$, since decreasing $\eta$ enlarges the set for large $N$. Use the first-convergent argument with $m=2L+1$, $n=2N-1$. The error in $g^2\lambda_r=a+o(1)$ becomes $O_C((\log\log N/\log N)^{2+\eta}+n^{-2})$. Thus the same first convergent and index $r=3j-2$ are forced. From $2^{j-1}(j-1)!\le q_r\le 2N$ we get $j=O(\log N/\log\log N)$ by taking logarithms of the largest half of the factorial factors. The error in $g^2\lambda_r$ is therefore $O_C(j^{-2-\eta})$. Multiplication by $\lambda_r^{-1}$ gives
$$
s=g^2=a\left(J+\frac{1}{4j}+O_C(j^{-1-\eta})\right),\qquad J=2j+1.
$$
Substitute $s\sim 2aj$ and $s-2aj=O(1)$ into the correction term. Then
$$
J=Bs-\frac K{s}+O_C(s^{-1-\eta}),\qquad K=a/2,\quad B=1/a .
$$

**Separate equal rational values.** In lowest terms $J/s=u/v$ with $s=dv$. The last formula gives $d^2\tau=K+O_C(s^{-\eta})$ with $\tau=v^2(B-u/v)>0$. The irrationality exponent of $a=\sinh(1)/3$ is two by the theorem of Fischler and Rivoal. Indeed $\sinh(z)/3$ is an $E$-function with rational Taylor coefficients (its normalized coefficients are $0$ or $1/3$ and it satisfies $f''=f$). Its value at $1$ is transcendental, since algebraicity would make $e$ algebraic by $e^2-6ae-1=0$. A nonzero number and its reciprocal have the same irrationality exponent: invert rational approximations in a compact neighborhood disjoint from zero, where the numerator and denominator are comparable. Thus $|B-u/v|\gg_\eta v^{-2-\eta}$ for all $u,v$, $v>0$. [Fischler and Rivoal, Rational approximations to values of $E$-functions](https://arxiv.org/abs/2312.12043)

We obtain $d\ll_{C,\eta}v^{\eta/2}$. Two multipliers $d_1<d_2$ for one reduced fraction would give a difference of at least $(2d_1+1)\tau\gg 1/d_1 \gg_{C,\eta} v^{-\eta/2}$ in $d^2\tau$, while the two errors sum to $O_C(v^{-\eta})$. This is impossible for large $v$. Bounded denominators occur at only finitely many eligible cutoffs since $J/s\to B$ as $N\to\infty$. Each reduced fraction therefore gives at most one sufficiently large cutoff. The integer $J$ is also unique for each sufficiently large $s$ by the displayed expansion.

**Apply the gap among triples.** For three eligible $s$ in $[T,RT]$ the error in each nonzero integer determinant is now $O_C(R/T^\eta)$. The polynomial identity above gives $|K^2 A_0-C_0|\ll_C R^6/T^\eta$, where $C_0>0$ and $|A_0|\ll R^4$. Here even the degree-four transcendence estimate can be replaced by the same $E$-function theorem. The number $K^2=\sinh^2(1)/36$ is transcendental and has irrationality exponent two. Indeed $\sinh^2(z)/36=(\cosh(2z)-1)/72$ has normalized rational coefficients $0$ or $2^k/72$ for $k>0$, and satisfies $f'''=4f'$. If $A_0\ne0$, irrationality exponent two implies $|K^2 A_0-C_0|\gg |A_0|^{-2}\gg R^{-8}$, by using exponent three for rational approximations. If $A_0=0$, the difference is at least one. Choosing $R=T^{\eta/20}$ contradicts the upper estimate for large $T$, since the two bounds require $T^\eta\ll_C R^{14}$. These intervals cover $s\le S$ in $O_\eta(\log\log S)$ steps. As $s\ll\log x$, the count follows. For large $N$ at most one endpoint qualifies because a single increment near the crossing is comparable to $1/N$.


**Version using the journal-published degree-two estimate.** The authors list the general $E$-function theorem as a submitted preprint. The same upper count holds for the exponent $13/6+\epsilon$ using only the published degree-two and degree-four estimates for $e$ cited above. Here $\eta=1/6+\epsilon$; we may assume $0<\eta\le1$. When $u/v$ is close to $B$, evaluating $u(X^2-1)-6vX$ at $e$ and applying the degree-two estimate yields $|B-u/v|\gg_\rho v^{-3-\rho}$ for each $\rho>0$. Consequently $d^2\ll_\rho v^{1+\rho}$ and, since $s=dv$, $d\ll_\rho s^{(1+\rho)/(3+\rho)}$. [Submitted status in Fischler's list](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/publi.html)

If $d_1<d_2$ are admissible for the same $v$, write $v=w h^2$ with $w$ squarefree. The requirement that $d_i v$ is a square gives $d_i=w b_i^2$. Thus $d_2-d_1\ge 2\sqrt{d_1}$ and $(d_2^2-d_1^2)\tau\gg d_1^{-1/2}$. Choose $\rho$ so small that $(1+\rho)/(2(3+\rho))<\eta$. Then the last jump exceeds the two errors, which are $O(s_1^{-\eta})$ with $s_1=d_1 v$. This gives the same uniqueness. Applying the published degree-four bound to the triple determinant as above, with $R=T^{\eta/50}$, completes this version.


## A first-order count at larger error scales

Write $T_x=\log x/\log\log x$ for $x>e$. For a start $N\ge3$ and endpoint $L\ge N$, put $\Delta(N,L)=\sum_{i=N}^L 1/i-1$. Fix $C>0$ and $0<\beta<5/4$. The number of starts $N\le x$ with an endpoint satisfying $|\Delta(N,L)|\le C/(N^2T_N^\beta)$ is asymptotic to
$$
\frac{2\sqrt{2}\,eC}{(3-2\beta)\sqrt a}\,T_x^{3/2-\beta},
\qquad a=(e-e^{-1})/6 .
$$
Each sign contributes half this leading term. For $0<\beta<1$ the proof requires only counting integers in an interval. At $\beta=1$ Weyl equidistribution suffices. For $1<\beta<5/4$ the proof below uses the Fischler–Rivoal preprint as above. Lim and Steinerberger, §3.2, already prove a count in a rational quadratic model and use it to establish infinitely many harmonic approximations along a subsequence. Here we count the actual starts at every sufficiently large bound $x$ and keep the leading constant. [Lim and Steinerberger, §3.2](https://arxiv.org/html/2405.11354v3#S3.SS2)

**Correspondence.** Since $N^2|\Delta|\to0$ along qualifying starts, the first-convergent argument gives $n=2N-1=gq_{3j-2}$, $m=2L+1=gp_{3j-2}$ with $j,g$ odd, $g^2\sim 2aj$. Conversely every large odd $j$ and odd positive $g$ with $g^2\sim2aj$ determines integers $N,L$ by these formulas. The two convergent entries are odd, as follows from the recurrence modulo two (equivalently, Lim–Steinerberger, Lemma 2); in zero-based indexing the entries at indices $3j-2$ always have odd numerator and denominator. Put $s=g^2$, $J=2j+1\equiv3\bmod 4$, and $B=1/a$. The recurrence for $q_r$ bounds $q_{3j-2}$ below by $2^{j-1}(j-1)!$ and above by the product of the factors $(a_i+1)$ for $1\le i\le 3j-2$, which is at most $O(1)^j j!$. Thus $\log q_{3j-2}=j\log j+O(j)$. Since $g\asymp\sqrt j$, we have $T_N/j\to1$ uniformly for such candidate pairs.

From the midpoint harmonic formula and $m/n=e+s\lambda_r/n^2$ we get
$$
4eN^2\Delta=s\lambda_r-a+O(1/n),\qquad
\lambda_r^{-1}=J+O(j^{-1}).
$$
These errors are uniform in the indicated range since $s\lambda_r=O(1)$. Consequently the two-sided window is squeezed between
$$
|Bs-J|\le(D\pm o(1))g^{-\gamma},\qquad
\gamma=2\beta-2,\qquad
D=\frac{8eC}{a}(2a)^{\beta-1}.
$$
Here the smaller window implies qualification and qualification implies the larger window: multiply the previous display by $\lambda_r^{-1}/a$, use $T_N\sim j\sim s/(2a)$ and observe that the additive $O(j^{-1})$ is $o(j^{1-\beta})$. Conversely, every integer $J\equiv3\bmod4$ in either window has $j=(J-1)/2\sim s/(2a)$, so the expansions apply. The same sandwich holds for each sign using one side of the symmetric window, with an $o(g^{-\gamma})$ shift at zero. Also $N\le x$ corresponds, up to a multiplicative $1+o(1)$ enlargement or contraction, to $g\le G=\sqrt{2aT_x}$. Distinct $(g,j)$ producing qualifying endpoints give distinct starts: at large $N$ two endpoints cannot both qualify since consecutive harmonic sums there are separated by $\asymp 1/N$, and the reduced fraction determines $(g,j)$ from $(N,L)$.

**Count the window.** If $\gamma<0$, its length tends to infinity. For each odd $g$ the number of eligible $J$ is $Dg^{-\gamma}/2+o(g^{-\gamma})$ by counting the class $3\bmod4$ in the window. If $\gamma=0$, Weyl's theorem for the irrational quadratic sequence $Bg^2/4$ on odd $g$ gives the same average, allowing multiplicity if the interval has length greater than one. For $0<\gamma<1/2$ we use the following uniform interval-count bound for $k\le Y$:
$$
\#\{1\le k\le Y:\,\{B(2k+1)^2/4\}\in I\}
=Y|I|+O_\epsilon(Y^{1/2+\epsilon}).
$$
To verify it, set $f(k)=B(2k+1)^2/4$, $e(t)=\exp(2\pi it)$, and $S_h=\sum_{k\le Y}e(hf(k))$. Opening the square and bounding the shifted inner geometric sum gives
$$
|S_h|^2\ll Y+\sum_{1\le m<Y}\min(Y,\|2Bhm\|^{-1}).
$$
For $H\le h<2H$ with $H\le Y$, sum this inequality and group terms by $z=hm\le2HY$. Each integer $z$ occurs at most $O_\rho((HY)^\rho)$ times by the divisor bound. Since $2B$ has irrationality exponent two, the points $2Bz$ modulo one for $0\le z\le2HY$ are separated by $\gg_\rho (HY)^{-1-\rho}$. Ordering their distances to zero gives $\sum_{1\le z\le2HY}\min(Y,\|2Bz\|^{-1})\ll_\rho (HY)^{1+2\rho}$. Hence $\sum_{H\le h<2H}|S_h|^2\ll_\rho (HY)^{1+3\rho}$. Apply Cauchy–Schwarz to each dyadic block of $\sum_{h\le Y}|S_h|/h$ and then the Erdős–Turán discrepancy inequality. Choosing $\rho$ sufficiently small gives the stated uniform error.

For completeness, take a fixed ratio $b>1$ and partition the odd $g\le G$ into blocks $(Z/b,Z]$, with $Z=G,G/b,\ldots$. On each block sandwich $Dg^{-\gamma}$ by $DZ^{-\gamma}$ and $Db^\gamma Z^{-\gamma}$. The count for either fixed width equals its mean over the odd integers plus $O_\epsilon(Z^{1/2+\epsilon})$; a block follows by subtracting two prefix counts. Summing all these errors gives $O_{b,\epsilon}(G^{1/2+\epsilon})=o(G^{1-\gamma})$. The two approximating means differ by at most a factor $b^\gamma$, which tends to one as $b\downarrow1$. The same estimates give one half the leading term for one-sided windows and absorb the vanishing shifts and cutoff factors in the sandwich.

In every case the two-sided count is
$$
\frac D4\frac{G^{1-\gamma}}{1-\gamma}(1+o(1)).
$$
The factor $1/4$ combines the density $1/2$ of odd multipliers with the two-sided length and the spacing four of the allowed $J$. Substitution of $D,\gamma,G$ gives the displayed constant.
