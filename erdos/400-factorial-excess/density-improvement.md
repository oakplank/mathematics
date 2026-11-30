# A density-one improvement for two factorials in Erdős Problem 400

Jacob Branch (@oakplank), with proof development by Codex. Research preprint, 29 November 2026.

For each positive integer $n$, put $g_2(n)=\max\{a+b-n:a!b!\mid n!,\ a,b\ge1\}$. We prove

$$g_2(n)\ge \frac{121}{100}\log n\qquad\text{for a set of positive integers of natural density one}.\tag{1}$$

Here and below $\log$ denotes the natural logarithm. In particular $\liminf_{x\to\infty}(x\log x)^{-1}\sum_{n\le x}g_2(n)\ge1.21$. Li's Theorem 1.1 gives every coefficient strictly below $3/\log 12=1.2072888\ldots$ and credits Sam Korsky for independently obtaining that bound. The catalogue asks for the actual asymptotic on average and at almost all integers. The argument below improves the lower bound in both questions for two factorials. [Li, *Prime-Power Rarefaction and a Density-One Lower Bound for Erdős Problem 400*](https://arxiv.org/html/2606.23661v2) · [Erdős Problem 400](https://www.erdosproblems.com/400)

## A mixed binary and ternary expansion

Write $s_p$ for the sum of the base-$p$ digits. Define $\theta=\log_2(18/17)$. For $d$ uniformly distributed on the integers in $[0,3^N)$, there are deterministic nonnegative integers $e=e(d),f=f(d)$ with $e+f=d$ and

$$s_2(e)=(\theta/3+o(1))N,\qquad s_3(f)\le(1-17\theta/27+o(1))N\tag{2}$$

in probability as $N\to\infty$. The one-sided assertion means that the probability of exceeding the stated coefficient by any fixed positive amount tends to zero.

Designate $k$ if $2\le k<N$ and some power $q_k$ of two lies in $((17/9)3^k,2\cdot3^k]$. There is at most one such power. The designated scales have count $(\theta+o(1))N$ by equidistribution of $k\log_2 3$ modulo one. Equidistribution here follows from the geometric-sum criterion for an irrational rotation. The powers $q_k$ at different designated scales are distinct. Put $\Delta_k=2\cdot3^k-q_k<3^{k-2}$.

Start with residual $R=d$ and $e=f=0$. At stage $k=N-1,\ldots,0$, write $R=z3^k+w$ with $0\le w<3^k$ and $z\in\{0,1,2\}$. If $k$ is designated and $z=2$, add $q_k$ to $e$, add $\lfloor(w+\Delta_k)/3^k\rfloor3^k$ to $f$, and replace $R$ by $(w+\Delta_k)\bmod 3^k$. Otherwise add $z3^k$ to $f$ and replace $R$ by $w$. Each stage preserves $e+f+R=d$. The last residual is zero, and each base-three position of $f$ is assigned once.

Conditioned on the already processed digits $z_{N-1},\ldots,z_{k+1}$, $R$ is uniform on $[0,3^{k+1})$. Indeed, for each fixed $z$, the update of $w$ is a permutation of $[0,3^k)$. Induction shows that the processed digits are independent and uniform. Write $S$ for the number of switches, $O$ for the number of their overflows. Then $s_2(e)=S$, $s_3(f)=\sum z_k-2S+O$. At an overflow the next residual is less than $3^{k-2}$. The next two processed digits are therefore zero. Thus $O$ is bounded by the number of designated $k$ with $(z_k,z_{k-1},z_{k-2})=(2,0,0)$. Each indicator has mean $1/27$ and is independent of indicators more than two indices away. Chebyshev's inequality gives $O\le(\theta/27+o(1))N$ in probability. The same inequality gives $S=(\theta/3+o(1))N$ and $\sum z_k=(1+o(1))N$. This proves (2).

## A count of representations in a short interval

Fix a large real $X$. Take $A=2^L$, $B=3^M$, $T=3^N$, with

$$L=\lfloor0.695\log_2X\rfloor,\quad M=\lfloor0.805\log_3X\rfloor,\quad N=\lfloor0.501\log_3X\rfloor.$$

For every $n\in[X,2X]$ and every fixed integer $r=O(\log X)$, the number of pairs of integers $u,v$ satisfying

$$X/4\le Au<X/2,\qquad 0\le d=Au+Bv-n-r-2<T\tag{3}$$

is $(1/4+o(1))XT/(AB)$, uniformly in $n$. In particular each such $Bv$ lies in $[X/3,2X]$ for all large $X$.

To prove the count, use the lattice $\Lambda=\{(Au/X,(Au+Bv)/T):u,v\in\mathbb Z\}$. Its covolume is $D=AB/(XT)\asymp X^{-0.001}$. We first show that its shortest nonzero vector in the maximum norm has length greater than $X^{-0.00075}$ for all large $X$. Otherwise $x=Au,y=-Bv$ satisfy

$$|x|\le X^{1-0.00075},\qquad |x-y|\le T X^{-0.00075}\le X^{0.50025}.$$

Both coordinates must be nonzero since $A,B\gg X^{0.50025}$. Apply the rational $S$-adic Subspace Theorem with places $\infty,2,3$, with linearly independent forms $(x,x-y)$ at infinity and $(x,y)$ at each finite place. The product of their absolute values is bounded by

$$|x|\,|x-y|/(AB)\ll X^{-0.0005}.$$

We used $A\mid x$ and $B\mid y$. Reduction by a common positive integer $h$ only decreases this product, since $h|h|_2|h|_3\ge 1$. The height of the resulting primitive vector is at most $2X$. The Subspace Theorem puts all such nonzero pairs, for large $X$, on finitely many fixed rational lines. For a line spanned by coprime nonzero integers $(x_0,y_0)$ write $(x,y)=t(x_0,y_0)$. Its multiplier is a multiple of both $A/\gcd(A,|x_0|)$ and $B/\gcd(B,|y_0|)$. These two divisors are coprime. Therefore $|t|\gg_{x_0,y_0} AB\gg X^{1.5}$, which contradicts the height bound. [Evertse, *The p-adic Subspace Theorem*](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf)

Minkowski's second theorem on the square $[-1,1]^2$ now gives a second successive minimum $O(DX^{0.00075})=O(X^{-0.00025})$. In two dimensions the lattice has a basis with both lengths bounded by a constant times its second minimum. For example, take a primitive shortest vector and complete it to a basis. Reduce the second vector along the first so its parallel component is at most half the first vector's Euclidean length. Its perpendicular component is the least positive lattice height over the first vector, at most the length of an independent vector attaining the second minimum, up to the equivalence of Euclidean and maximum norms. A fundamental parallelogram thus has diameter $o(1)$. Tiling by its translates shows that the count in every translate of $[1/4,1/2)\times[0,1)$ is $(1/4+o(1))/D$. Indeed the tiles intersecting the boundary fit in an $o(1)$-width boundary strip. This proves (3).

## The digit budgets at fixed primes

Put $r=\lceil1.21\log(2X)\rceil$. Work first on the product of three independent uniform integer intervals

$$Au\in[X/4,X/2),\quad Bv\in[X/3,2X],\quad 0\le d<T.$$

The first two conditions restrict $u$ and $v$ to intervals of lengths $U\asymp X^{0.305}$ and $V\asymp X^{0.195}$. Define

$$a=Au-1-e(d),\quad b=Bv-1-f(d),\quad n=a+b-r.$$

All three integers have size comparable to $X$. Moreover $n=Au+Bv-2-d-r$ agrees with (3). For each fixed $d$, the shifts $-1-e(d)$ and $-1-f(d)$ have size at most $T$. In particular $e<A$ and $f<B$.

We use the following shift-uniform consequence of Li's Proposition 5.4. Fix a prime $p$, a finite set of primes $S$ excluding $p$, and a constant $C$. Let $1\le Q\le W^C$ have prime factors only in $S$, and let $t$ run through an interval of $\asymp W$ consecutive integers with $t\asymp W$. For each integer shift $h$ such that $Qt+h\asymp QW$ throughout the interval, with fixed comparison constants, one has

$$s_p(Qt+h)=\frac{p-1}{2}\log_p(QW)+o(\log W)\qquad\text{in probability},\tag{4}$$

uniformly in the displayed data. Li's stated Theorem 1.4 assumes a polylogarithmic shift. In the proof of Proposition 5.4, formula (5.8) bounds the discrepancy of one or two central digit positions by absolute exponential sums in which $h$ contributes only a constant phase. All the estimates in that proposition and Lemma 5.5 are therefore independent of $h$. Removing the top and bottom $\delta\log_p(QW)$ positions, the remaining sum has variance $O(\log W\log\log W)+o((\log W)^2)$ by (5.12). The comparison $Qt+h\asymp QW$ gives the same $O_p(\delta\log W)+O_p(1)$ bound on the omitted-digit deviation as in the paragraph after Li's (5.12). Chebyshev's inequality and then $\delta\downarrow0$ prove (4). [Li, Proposition 5.4, Lemma 5.5 and the proof of Theorem 1.4](https://arxiv.org/html/2606.23661v2#S5)

Condition on $d$. At each fixed $p\ne2$, apply (4) to $a$ with $Q=A$. At each fixed $p\ne3$, apply it to $b$ with $Q=B$. These digit sums, divided by $\log X$, converge in probability to $(p-1)/(2\log p)$ uniformly in $d$. The exceptional same-base digits satisfy the exact identities

$$s_2(a)=s_2(u-1)+L-s_2(e),\qquad s_3(b)=s_3(v-1)+2M-s_3(f).$$

Indeed the next $L$ binary digits are the complement of $e$ among $L$ digits, and the next $M$ ternary digits are the complement of $f$ among $M$ digits. The ordinary digit sums of the interval variables $u-1,v-1$ obey (4) with $Q=1$. For every fixed prime $p$ the target $n$ has the usual upper digit sum $(p-1)\log_p X/2+o(\log X)$ outside a set of $o(X)$ targets in $[X,2X]$, again by (4) with $Q=1$. Such targets can be discarded directly. All uses of $o(\log X)$ in probability allow any fixed positive error in the coefficient.

By Legendre's formula $a!b!\mid n!$ at $p$ is equivalent to $s_p(a)+s_p(b)-s_p(n)\ge r$. At two and three, (2) and (4) give the following lower coefficients of $\log X$ for the digit difference, outside $o(UVT)$ triples and the above exceptional targets:

$$C_2=\frac{1.695}{2\log2}-\frac{0.501\,\theta}{3\log3}>1.21014,$$
$$C_3=\frac{1.805-0.501(1-17\theta/27)}{\log3}>1.21062.$$

Both strictly exceed $1.21$. The decimal comparisons can be checked by $0.69314718<\log2<0.69314719$, $1.09861228<\log3<1.09861230$ and $0.08246215<\theta<0.08246217$. At each fixed $p\ge5$ the coefficient is $(p-1)/(2\log p)\ge2/\log5>1.24$. Thus all primes up to any fixed $P$ work together outside $o(UVT)$ triples and $o(X)$ discarded targets.

## The other primes and the density conclusion

For the other primes it is useful to write $m=a+b$. The required condition becomes

$$v_p\binom ma\ge v_p\Big(\prod_{0\le j<r}(m-j)\Big).\tag{5}$$

The left side counts carries in base $p$ by Kummer's theorem. If $H=\max_{0\le j<r}v_p(m-j)$, the right side is at most $r/(p-1)+H$, by counting the multiples of each $p^i$ in an interval of length $r$.

Choose $P\ge7$ sufficiently large that $30\log p/(p-1)<1/10$ for all $p>P$, and work conditionally on any fixed $d$. For $P<p\le Y=(\log X)^4$ put $t=\lfloor\log_p X/12\rfloor$. Since both steps $A,B$ are units modulo $p^t$, the bottom $t$ base-$p$ digits of $a,b$ differ in total variation from two independent uniform $t$-digit strings by $O(p^t/U+p^t/V)=O(X^{-0.10})$. For uniform strings, each position independently contributes a direct carry if its two digits sum to at least $p$. This has probability $(p-1)/(2p)\ge3/7$. A Chernoff bound thus gives at least $t/3$ carries except with probability $O(e^{-ct})$ for an absolute $c>0$.

Conditionally also on $a$, a union bound over $j$ gives $\Pr(H>\lfloor t/10\rfloor)\le r(p^{-\lfloor t/10\rfloor-1}+1/V)$. The sums over $P<p\le Y$ of these probabilities, the total-variation errors and the Chernoff errors all tend to zero. Indeed $t\gg\log X/\log\log X$ throughout this range and $p^{-\lfloor t/10\rfloor-1}\le X^{-1/120}p^{1/10}$. On the remaining triples, $r/(p-1)+t/10<t/3$ by the choice of $P$. This proves (5) simultaneously over these primes, uniformly in $d$.

Finally $p>Y>r$ can divide at most one $m-j$ for $0\le j<r$. If $p^h\mid m-j$, then the bottom $h$ digits of $m$ equal the digits of $j<p$. If $a\bmod p>j$, adding $a$ and $b$ must generate a units carry and this must propagate through the next $h-1$ zero output digits. Therefore failure of (5) requires $p\mid a-i$ and $p\mid b-i'$ for some $0\le i,i'<r$. Each $a-i$ is positive and $O(X)$, so after fixing $a$ there are only $O(r\log X)$ candidate primes. For each prime the probability of $p\mid b-i'$ for any $i'<r$ is at most $r(1/Y+1/V)$. The failure probability is $O(r^2\log X(1/Y+1/V))=o(1)$ uniformly in $d$. This also covers prime-power divisibility.

There are $o(UVT)$ bad triples in the product box, apart from the $o(X)$ discarded targets. Each target in $[X,2X]$ has $(1/4+o(1))XT/(AB)$ triples by (3), all in that product box. Since $UV\asymp X^2/(AB)$, at most $o(X)$ further targets can lose all of their triples. Every remaining target has $g_2(n)\ge r\ge1.21\log n$. Summing over dyadic intervals proves (1). For the average, $g_2(n)\ge0$ everywhere, and deleting a density-zero set changes $\sum_{n\le x}\log n$ by $o(x\log x)$. This proves the claimed lower bound for the normalized average.
