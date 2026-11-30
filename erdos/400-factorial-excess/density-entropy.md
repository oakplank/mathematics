# A density-one lower bound of 1.337 for Erdős Problem 400

Jacob Branch (@oakplank), with proof development by Codex. Research preprint.

Let $g_2(n)$ be the largest $a+b-n$ over positive integers with $a!b!\mid n!$. For a set of integers of natural density one,

$$g_2(n)\ge 1.337\log n.$$

Consequently $\liminf_{x\to\infty}\sum_{n\le x}g_2(n)/(x\log x)\ge1.337$. Here $\log$ denotes the natural logarithm. The new ingredient is a mixed-base representation of almost all integers in a translated interval. It replaces the finite digit policy in the [1.26 proof](density-five.md). The last section reaches the stated coefficient by counting representations in ordinary arithmetic progressions. The exact coefficient for typical $n$ is still undetermined. [Erdős Problem 400](https://www.erdosproblems.com/400) · [Li, Theorem 1.1](https://arxiv.org/html/2606.23661v2#S1)

Korsky's first argument on the forum applied Pomerance's theorem to obtain a summatory coefficient of $1/(2\log4)$. Sothanaphan pointed to related central-binomial results. Korsky then announced the stronger coefficient $3(k-1)/\log12$ on 20 June 2026. For $k=2$ the lower coefficient in this manuscript exceeds that announced value by about 0.12971. The conjectured typical coefficient $1/\log2$ remains open. [Pomerance, Theorem 1](https://math.colgate.edu/~integers/aa47/aa47.pdf) · [Korsky, Sothanaphan and Li, June discussion](https://www.erdosproblems.com/forum/thread/400)

Li obtains every coefficient below $3/\log12=1.2072888\ldots$ and credits Sam Korsky with an independent announcement. In Li's construction the chosen binary and ternary powers must fit inside a single representation budget. The digit sets below handle the excess when their product exceeds that budget. [Li, §§1.2–1.3](https://arxiv.org/html/2606.23661v2#S1.SS2)

The [finite checker](check_density_entropy.py) proves the strict entropy and digit inequalities with rational intervals. It also brackets the pure-power constant and checks its defining minimization on the first 257 integers.

## The digit sets

Take binary words of length $B$ with exactly $0.029B$ ones and with their last digit equal to one. Take ternary words of length $B$ with frequencies $(0.622,0.265,0.113)$ for the digits $(0,1,2)$. Choose $B$ divisible by 1000. The two digit sets have sizes $\binom{B-1}{0.029B-1}$ and $\binom{B}{0.622B,0.265B,0.113B}$, respectively. Allow arbitrary concatenations in each base. The resulting sets of real fractions in $[0,1]$ have dimensions $\log(\#\text{words})/(B\log p)$ in base $p$. By Stirling's formula their dimensions sum, as $B\to\infty$, to

$$
\frac{H(0.971,0.029)}{\log 2}+
\frac{H(0.622,0.265,0.113)}{\log 3}>1.0027,\qquad
H(w)=-\sum_jw_j\log w_j .
$$

Fix a sufficiently large $B$ so the sum exceeds one. Each binary word costs exactly $0.029B$ in digit sum. Each ternary word costs exactly $0.491B$.

We use the following consequence of Shmerkin's convolution theorem. If $K_2,K_3$ are these two sets and $\lambda$ stays in a compact subinterval of $(0,\infty)$, then $K_2+\lambda K_3$ meets at least $2^{J-o(J)}$ intervals of the dyadic mesh of width $2^{-J}$, uniformly in $\lambda$. Indeed, put equal probabilities on all words of each alphabet. Their $L^2$ dimensions equal their dimensions above. The block contractions $2^{-B},3^{-B}$ have irrational logarithmic ratio. Distinct cylinder translations at depth $k$ in either system are separated by at least $p^{-Bk}$, as required in Theorem 7.2. The model in Lemma 7.1 and Theorem 1.11 give a sum of squared cell masses $\le 2^{-J+o(J)}$ uniformly in its phase. Cauchy–Schwarz gives the claimed cell count. The dilation interval in Lemma 7.1 spans a full period in $\log\lambda$. A bounded factor outside it requires only boundedly many initial blocks of the second set. Keeping one cylinder, or taking a finite union of cylinders when converting back, changes covering numbers by at most constant factors. [Shmerkin, Theorem 1.11, Lemma 7.1, and proof of Theorem 7.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v189-n2-p01-s.pdf)

## Lifting the cell count to almost every target

Let $M=2^J\to\infty$ and let $W$ be a positive power of two. Let $e$ range over the integers obtained by concatenating as many full binary blocks as fit in $J-3$ digits. Write $A_2$ for two raised to this total digit length, so $2^{-B-3}M<A_2\le M/8$. Take the largest power $V$ of three at most $W$. Let $f$ range over $V$ times all integers made from as many full ternary blocks as fit below $MW/(8V)$, meaning that their full place-value range $A_3=3^{Bh}$ satisfies $VA_3\le MW/8<3^BVA_3$. Define

$$S=\{\lfloor(We+f)/W\rfloor:e,f\text{ as above}\}\subset[0,M).$$

After division by $WA_2$ these finite sums approximate the whole set $K_2+\lambda K_3$ to within $O_B(1/M)$, where $\lambda=VA_3/(WA_2)$ is bounded above and away from zero in terms of $B$. To see this, truncate each infinite expansion after the chosen number of blocks. Its remaining tail has size at most one unit of its last integer place, which before division is at most $W$ in both coordinates. Each element of $S$ accounts for at most $O_B(1)$ cells of mesh $1/M$ in the normalized sum. Hence $|S|\ge 2^{J-o(J)}$.

For a uniform integer $u$ in $[0,M)$, the least number $D(u)$ of binary digits that have to change to reach $S$ is $o(J)$ in probability. Indeed $D$ changes by at most one when a bit changes, and $\Pr(D=0)=2^{-o(J)}$. The bounded differences inequality gives $\Pr(D=0)\le \exp(-2(\mathbb E D)^2/J)$, so $\mathbb E D=o(J)$. Markov's inequality proves the assertion.

For each $u$, choose a nearest $s\in S$ and a representation $s=e+\lfloor f/W\rfloor$, using the least available tuple to break ties. Put

$$E=W(M+e+u-s),\qquad F_h=f.$$

Both are nonnegative. In units of $W$, the added signed integer $u-s=P-N$ has nonnegative binary parts $P,N$ with at most $D(u)$ nonzero bits in total. The integer $M+e$ has a one in the last position of every complete binary block, and in position $J$. The gap between successive ones is at most $2B+4$, including the unused top positions. In subtracting $N$, a borrow stops at a one of $M+e$ unless that position also has a one of $N$. Thus each outgoing borrow lies at most $2B+4$ positions after a one of $N$. The digit sum increases by $O_B(D(u))$, as only changed positions of $N$ and positions receiving a borrow can produce a new one. Adding $P$ increases it by at most $s_2(P)$. This proves, in probability,

$$s_2(E)\le (0.029+o(1))J,\qquad
s_3(F_h)\le (0.491+o(1))\log_3 M.$$

The second bound holds for every input since $A_3\asymp_B M$. This borrow estimate is why the binary alphabet fixes one bit per block.

Take $w$ independent and uniform in $[0,W)$ and set $d=W(M+2+u)+w$. Then $d$ is uniform on a translated interval of length $MW$. Moreover

$$d=E+F_h+R,\qquad R=2W+w-(f\bmod W).$$

Conditional on $u$, the two upper contributions are fixed and $R$ is uniform on an interval of $W$ consecutive integers contained in $[W,3W)$. This preserves the randomness needed for the congruence at five.

## The normal order for sums of pure powers of two or three

The argument also gives a sharp statement independent of factorials. Let $h(n)$ be the fewest positive summands, each a power of two or a power of three, required to sum to $n$. Repetition is allowed. Define for $0<z<1$

$$P(z)=\frac{\log(1+z)}{\log2}+\frac{\log(1+z+z^2)}{\log3},\qquad c(z)=zP'(z).$$

There is a unique $z_*\in(0,1)$ such that $P(z_*)-c(z_*)\log z_*=1$. Its numerical value is approximately $0.1522809943$. Then

$$\frac{h(n)}{\log n}\ \longrightarrow\ c(z_*)=0.3444956653\ldots\quad\text{in natural density}.$$

This is a typical-input statement for positive summands. Hajdu and Tijdeman studied the least omitted integer for a prescribed number of summands, allowing several choices of coefficients including signs. [Hajdu and Tijdeman, §§1 and 4](https://math.unideb.hu/sites/default/files/inline-files/hajdtrev.pdf)

For every fixed $\epsilon>0$, the number of $2\le n\le X$ with $|h(n)/\log n-c(z_*)|>\epsilon$ is $O_\epsilon(X^{1-\delta_\epsilon})$ for some $\delta_\epsilon>0$.

To prove the lower bound, group the two kinds of summands and carry in each base. This gives $h(n)=\min_{e+f=n}(s_2(e)+s_3(f))$ for $e,f\ge0$. For $X\le n<2X$, both integers have at most $\log_pX+O(1)$ digits in their bases. Weight each pair of digit words by $z^{s_2(e)+s_3(f)}$, for fixed $0<z<1$. The sum of all these weights is $O_z(X^{P(z)})$ by the digit generating polynomials. The number of pairs of total cost $\le c\log X$ is at most $O_z(X^{P(z)-c\log z})$. Take $z=z_*$ and $c<c(z_*)$. The exponent is strictly less than one. Thus a vanishing fraction of integers in the interval admit this cost.

For the upper bound consider the binary digit distribution proportional to $(1,z)$ and ternary digit distribution proportional to $(1,z,z^2)$. The total normalized digit cost is $c(z)$. Their normalized entropies sum to $P(z)-c(z)\log z$. This sum increases strictly from zero to two, since its derivative is $-c'(z)\log z>0$. Here $zc'(z)$ is the sum of the two positive digit variances divided by the corresponding logarithms. This also proves existence and uniqueness of $z_*$. Take $z>z_*$ sufficiently close to $z_*$. Approximate its probabilities by positive rational frequencies with combined entropy still above one. Use these frequencies for the two block alphabets, retaining the last binary bit condition. Stirling's formula once again gives a dimension sum above one for fixed large $B$. The preceding Hamming correction proof now applies with these digit costs. Take $W=1$. The translated intervals for $d$ are $[2^J+2,2^{J+1}+2)$ and $R=2$, which costs at most two additional binary units. Thus on each interval outside $o(2^J)$ integers, $h(d)/\log d$ lies below any prescribed constant greater than $c(z_*)$, by first choosing $z$ and the rational approximation sufficiently close. Summing the dyadic estimates proves the density assertion.

For the power saving, leave a fixed positive cost margin after choosing the alphabets. The bound $O_B(D(u))$ then permits $D(u)\le\eta J$ for some fixed $\eta>0$. Since $\mathbb E D=o(J)$, bounded differences gives $\Pr(D>\eta J)\le\exp(-\eta^2J/2)$ for all sufficiently large $J$. The lower-tail count above already has a power saving. Summing over dyadic intervals proves the stated bound.

## Applying the split to factorials

Use the construction and counting argument of the [density-one proof at five](density-five.md) with exponents

$$
\ell=0.939,\quad m=0.9388,\quad k=0.0606,\quad t=0.93865,\quad
t_0=0.0608,\quad t_1=0.0607 .
$$

Specifically take $A=2^{\lfloor\ell\log_2X\rfloor}5^{\lfloor k\log_5X\rfloor}$, $B_3=3^{\lfloor m\log_3X\rfloor}$, and write $F=5^{\lfloor k\log_5X\rfloor}$. Choose powers of two $W\asymp X^{t_0}$ and $M\asymp X^{t-t_0}$. The error interval for $d=Ai+B_3j-n-r-2$ is the translated interval above. The lattice count is uniform in this translation, and has main term $XMW/(4AB_3)$. Its determinant has exponent $\ell+k+m-1-t=-0.00025$. For clarity, excluding a first minimum $\le X^{-0.00018}$ gives the Subspace Theorem product bound $O(X^{0.00025-2(0.00018)})=o(1)$ with a fixed negative exponent. In that test both moduli exceed the allowed difference $O(X^{t-0.00018})$, and $AB_3\asymp X^{1.9384}$ excludes all fixed rational lines. The second minimum is then $O(X^{-0.00007})$. These estimates prove the required uniform count by lattice tiling.

For each $u$ choose an integer $E_\ell\equiv-E\bmod F$ in $[X^{t_1},2X^{t_1}]$ of digit sum $\le(t_1/(2\log2)+o(1))\log X$. The shift-uniform digit estimate (4) in the [first density proof](density-improvement.md) provides such a choice, since the progression contains $\asymp X^{t_1-k}$ candidates and $t_1>k$. Conditional on $u$, the integer $R-E_\ell$ is positive for large $X$ and uniform on an interval of length $W$ contained in $[0,3W)$. All but $o(W)$ integers in this latter interval have ternary digit sum at most $(t_0/\log3+o(1))\log X$. This estimate follows from independent uniform digits on the smallest ternary power interval containing $[0,3W)$, whose length is $O(W)$. Thus the same bound holds in probability uniformly in $u$.

Now $e'=E+E_\ell$ is a multiple of $F$, and $f'=F_h+R-E_\ell$ satisfies $e'+f'=d$. Both corrections are nonnegative and $O(MW)$, hence below $2^{\lfloor\ell\log_2X\rfloor}$ and $B_3$ for large $X$. Use $a=Ai-1-e'$ and $b=B_3j-1-f'$. The binary, ternary and quinary digit differences $s_p(a)+s_p(b)-s_p(n)$ have the following lower bounds as coefficients of $\log X$, in probability on the same product box and outside $o(X)$ exceptional targets as in the earlier proof:

$$
\begin{aligned}
C_2&=\frac{1+\ell-t_1}{2\log2}-\frac{0.029(t-t_0)}{\log2}>1.3181,\\
C_3&=\frac{1+m-t_0-0.491(t-t_0)}{\log3}>1.31709,\\
C_5&=\frac{2(1+k)}{\log5}>1.31797 .
\end{aligned}
$$

These decimal inequalities and the entropy comparison above can be checked using the positive series $\log y=2\sum_{j\ge0}z^{2j+1}/(2j+1)$ with $z=(y-1)/(y+1)$, bounding the tail by a geometric series. For $p\ge7$ fixed, the coefficient remains at least $3/\log7>1.54$. The hypotheses of the growing-prime sieve still hold: $i,j$ range independently over intervals of lengths $\asymp X^{0.0004}$ and $\asymp X^{0.0612}$. Conditioning on $d$ fixes both corrections. The choice of medium-prime depth $\lfloor0.00005\log_p X\rfloor$ in the earlier proof therefore has ample room in both intervals, and its large-prime bound is unchanged. Take $r=\lceil 1.317\log(2X)\rceil$. Legendre's formula, the uniform count per target, and dyadic summation finish the proof. [Fixed and growing prime estimates](density-improvement.md) · [Five-adic digit identity](density-five.md)

## Moving the five-adic condition to the ternary argument

We now prove the sharper coefficient stated at the start. Use binary digit frequencies $(0.9632,0.0368)$ and ternary frequencies $(0.652,0.251,0.097)$. Their normalized entropies sum to more than $1.0030$. The binary cost per binary digit is $q=0.0368$. The ternary cost per ternary digit is $\mu=0.445$. Use the same block construction, with the block length divisible by the denominators of these frequencies. Set

$$
\ell=0.999,\quad m=0.922,\quad k=0.076,\quad t=0.9995,\quad
t_0=0.0764,\quad t_1=0.0762.
$$

Put $L=\lfloor\ell\log_2X\rfloor$, $H=\lfloor m\log_3X\rfloor$, $K=\lfloor k\log_5X\rfloor$, and use $A=2^L$, $F=5^K$, $B_3=3^H F$. Again take powers of two $W\asymp X^{t_0}$ and $M\asymp X^{t-t_0}$. Let $I$ be the translated interval of length $T=MW$ from the mixed split, with endpoints $O(T)$. For each integer $i$ with $X/4\le Ai<X/2$ there are $T/B_3+O(1)$ integers $j$ with $d=Ai+B_3j-n-r-2\in I$, for every $n\in[X,2X]$. This follows by counting the terms of one arithmetic progression in $I$. Since $T/B_3\asymp X^{0.0015}$ and $X/A\asymp X^{0.001}$, summing over $i$ gives $(1/4+o(1))XT/(AB_3)$ uniformly in $n$. Each such $B_3j$ lies in $[X/3,2X]$ for large $X$.

For each upper digit string $u$ choose $F_\ell\equiv-F_h\bmod F$ in $[X^{t_1},2X^{t_1}]$ with $s_3(F_\ell)\le(t_1/\log3+o(1))\log X$. This uses the shift-uniform estimate (4) in base three, with multiplier $F$ and $\asymp X^{t_1-k}$ candidates. Given $u$, the residual $R-F_\ell$ is positive and uniform on an interval of length $W$ in $[0,3W)$. Its binary cost in probability is at most $(t_0/(2\log2)+o(1))\log X$. Set

$$e'=E+R-F_\ell,\qquad f'=F_h+F_\ell,\qquad
a=Ai-1-e',\qquad b=B_3j-1-f'.$$

Then $e'+f'=d$, $F\mid f'$, and both corrections are $O(T)=o(X)$. For any nonnegative $c$ with $p^sN>c$, digit complementation gives the exact identity

$$s_p(p^sN-1-c)=(p-1)s-s_p(c\bmod p^s)+s_p(N-1-\lfloor c/p^s\rfloor).$$

In particular an upper correction may exceed $p^s$. At two, use $s_2(e'\bmod 2^L)\le s_2(E)+s_2(R-F_\ell)$. At three, $F_h$ starts at digit $\log_3 V$ where $W/3<V\le W$. Only digits below $H$ contribute to $s_3(F_h\bmod 3^H)$. Each complete ternary block among these digits costs exactly $\mu B$; a partially included block costs at most $2B$. Therefore

$$s_3(f'\bmod 3^H)\le \mu(m-t_0)\log_3X + s_3(F_\ell)+O_B(1).$$

Here addition modulo $3^H$ can only reduce the sum of the two digit costs. At five, $F\mid f'$ gives $s_5(b)=4K+s_5(3^Hj-1-f'/F)$. For fixed $d$, the three high parts in these identities have sizes $\asymp X^{1-\ell}$, $\asymp X^{1-m}$, and $\asymp X^{1-k}$. Indeed the subtracted correction at each prime is $O(X^{t-1})$ times the unreduced high part. Their respective multipliers $1,F,3^H$ are coprime to the digit base. Thus the shift-uniform progression theorem estimates each of their digit sums as in the earlier proof. It also applies to $b$ at two, to $a$ at three and five, and to both arguments at the other fixed primes. Together with the usual target digit bound, this gives lower coefficients

$$
\begin{aligned}
C_2&=\frac{(1+\ell-t_0)/2-q(t-t_0)}{\log2}>1.33785,\\
C_3&=\frac{1+m-t_1-\mu(m-t_0)}{\log3}>1.33760,\\
C_5&=\frac{2(1+k)}{\log5}>1.33711 .
\end{aligned}
$$

All three exceed $1.337$. For $p\ge7$ fixed the coefficient again exceeds $1.54$. The medium-prime sieve with depth $\lfloor0.00005\log_pX\rfloor$ and the large-prime sieve apply unchanged. In their product box the independent intervals for $i$ and $j$ now have lengths $\asymp X^{0.001}$ and $\asymp X^{0.002}$, and both multipliers are coprime to every prime above five. Take $r=\lceil 1.337\log(2X)\rceil$. The count per target above and the original exceptional-triple bound imply that all but $o(X)$ targets in $[X,2X]$ have at least one pair passing every divisibility test. This proves the density-one and summatory claims. [Proof of the exceptional-triple bound](density-improvement.md)
