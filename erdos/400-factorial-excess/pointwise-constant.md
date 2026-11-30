# The sharp pointwise constant for two factorials in Erdős Problem 400

Jacob Branch (@oakplank), with proof development by Codex. Research preprint, 29 November 2026.

Let $g_2(n)=\max\{a+b-n:a!b!\mid n!\}$ for positive integers $a,b$. We prove

$$\limsup_{n\to\infty}\frac{g_2(n)}{\log n}=\frac1{\log 2}.$$

For every fixed $\epsilon>0$ and all sufficiently large $X$, at least $c_\epsilon X^{1/4}$ distinct integers in $[X,4X]$ have $g_2(n)\ge(1-\epsilon)\log_2 n$. Here $\log$ is the natural logarithm. The two main questions of #400 ask for the average and the behavior at almost every integer. The catalogue separately records that the best possible constant in the pointwise upper bound is unknown. Our theorem determines that pointwise constant for $k=2$. Li proves the upper bound we use and a density-one lower bound with coefficient $3/\log 12$. His paper credits Sam Korsky for independently announcing the latter coefficient. [Erdős and Graham, p. 77](https://mathweb.ucsd.edu/~ronspubs/80_11_number_theory.pdf) · [Erdős #400 and discussion](https://www.erdosproblems.com/forum/thread/400) · [Li, Theorems 1.1, 1.2 and 1.4](https://arxiv.org/html/2606.23661v2#S1.SS1)

Will Sawin gave the binary upper coefficient for two factorials in 2013. Scott Carnahan gave an explicit upper bound with a secondary term and computed examples close to it. The lower bound here addresses whether all prime divisibility tests can attain that leading coefficient. The last section strengthens the count to at least $X^{11/20}$ near-maximal examples and allows a single value of $a$ for each $X$. [Sawin's argument](https://mathoverflow.net/a/138023) · [Carnahan's bound and computations](https://mathoverflow.net/a/138124)

## Independent choices of the two factorials

Fix $0<\eta<\min(1/100,\epsilon/6)$. Set

$$L=\lfloor(1-\eta)\log_2 X\rfloor,\quad M=\lfloor(47/80)\log_3 X\rfloor,\quad K=\lfloor(13/80)\log_5 X\rfloor,$$
$$A=2^L,\quad B=3^M5^K,\quad r=\lfloor(1-4\eta)\log_2 X\rfloor.$$

Choose $u,v$ independently and uniformly from the integers in $[X/A,2X/A)$ and $[X/B,2X/B)$. Write $U,V$ for the sizes of these intervals. Then $U\asymp X^\eta$ and $V\asymp X^{1/4}$. Put

$$a=Au-1,\qquad b=Bv-1,\qquad m=a+b,\qquad n=m-r.$$

For large $X$ we have $n\in[X,4X]$. The map $(u,v)\mapsto n$ is injective. Indeed, $A(u-u')=B(v'-v)$ implies $B\mid u-u'$ since $A$ and $B$ are coprime. The absolute difference is at most $U<B$ for all large $X$. We show that the desired divisibility holds with probability tending to one. It is equivalent to

$$v_p\binom{m}{a}\ge v_p\big(m(m-1)\cdots(m-r+1)\big)\qquad\text{for every prime }p.\tag{1}$$

By Kummer’s theorem the left side counts carries when $a$ and $b$ are added in base $p$. By Legendre’s formula the same test is $s_p(a)+s_p(b)-s_p(n)\ge r$, where $s_p$ is the base-$p$ digit sum.

## Binary carries and fixed odd primes

With probability $1-o(1)$ we have $v_2(b)\le\eta\log_2 X$ and $\max_{0\le d<r}v_2(m-d)\le\eta\log_2 X$. Condition on $a$. Each failed condition prescribes one residue of $v$ modulo $2^{\lfloor\eta\log_2 X\rfloor+1}$ since $B$ is odd. Their total probability is $O((r+1)(X^{-\eta}+1/V))$. The bottom $L$ bits of $a$ are ones. A carry starts when the first one in $b$ occurs and continues through position $L-1$. The left side of (1) is at least $L-v_2(b)$. If the maximal valuation of a factor in the right side is $H$, counting the multiples of $p^j$ gives the useful bound

$$v_p\big(m(m-1)\cdots(m-r+1)\big)\le r/(p-1)+H.\tag{2}$$

Thus (1) holds at two, since $L-\eta\log_2 X\ge r+\eta\log_2 X$ for large $X$.

For a fixed odd prime we use Li’s normal-order theorem for digit sums along progressions whose multiplier has prime factors in a fixed finite set excluding $p$. We spell out the one uniformity needed here. If $D$ is such a multiplier, $1\le D\le T^C$ for fixed $C$, and $t$ ranges in a proportional interval of length $\asymp T$ with $Dt+d\asymp DT$ throughout, then, in probability,

$$s_p(Dt+d)=\tfrac{p-1}{2}\log_p(DT)+o(\log T).\tag{3}$$

The error in probability is uniform in the integer shift $d$ under the displayed size condition. Li states Theorem 1.4 with a polylogarithmic shift. His proof of Proposition 5.4 gives the same one- and two-position discrepancy estimates for arbitrary shifts because the shift multiplies the character sum by a complex number of modulus one. The mean and covariance estimates in Lemma 5.5 therefore remain uniform. The rest of the proof of Theorem 1.4 uses the shift bound only to put the top digit at $\log_p(DT)+O(1)$, as follows here from $Dt+d\asymp DT$. More explicitly, remove the top and bottom $\delta\log_p(DT)$ positions. Lemma 5.5 gives variance $O(\log T\log\log T)+o((\log T)^2)$ for the remaining digit sum. The omitted digits contribute a deviation at most $O_p(\delta\log T)$. Chebyshev's inequality followed by $\delta\downarrow0$ proves (3). [Li, proof of Proposition 5.4, Lemma 5.5 and Theorem 1.4](https://arxiv.org/html/2606.23661v2#S5)

Fix a finite set of odd primes. For every such $p$, (3) applied to $Au-1$ and, conditionally on $b$, to $Au+b-1-r$, gives $s_p(a),s_p(n)=\tfrac{p-1}{2}\log_p X+o(\log X)$ in probability. Uniformity in $b$ permits averaging the second estimate over $b$. For $p\ge7$, (3) with multiplier $B$ gives the same estimate for $s_p(b)$. For $p=3$ use

$$s_3(b)=2M+s_3(5^K v-1),$$

and use $s_5(b)=4K+s_5(3^M v-1)$ at five. The remaining multipliers are coprime to the digit base and bounded by a fixed power of $V$. Thus for each fixed odd $p$,

$$\frac{s_p(a)+s_p(b)-s_p(n)}{\log X}\ \longrightarrow\ \frac{(1+e_p)(p-1)}{2\log p}\quad\text{in probability},$$

where $e_3=47/80$, $e_5=13/80$, and $e_p=0$ for $p\ge7$. All the limits exceed $1/\log 2$. For three and five this follows from $3^{80}<2^{127}$ and $5^{40}<2^{93}$. For $p\ge7$ use that $(p-1)/\log p$ is increasing and $7<2^3$. Every prime in any fixed finite set therefore satisfies (1) simultaneously with probability $1-o(1)$.

## All remaining primes

Choose $P\ge7$, depending only on $\eta$, so large that $\log p/((p-1)\log 2)<\eta/100$ for $p>P$. Put $Y=(\log X)^4$. For $P<p\le Y$ let $t=\lfloor(\eta/4)\log_p X\rfloor$, which tends uniformly to infinity in this range. Both input progressions have steps prime to $p$. Their bottom $t$ digits as a pair differ in total variation from two independent uniform strings by at most $O(p^t/U+p^t/V)=O(X^{-\eta/2})$. This follows by counting each residue in the two intervals: the counts differ from interval length divided by $p^t$ by at most one.

For independent uniform strings, the $t$ events that the two digits in the same position sum to at least $p$ are independent, each of probability $(p-1)/(2p)\ge3/7$. Every such position gives a carry. A Chernoff bound shows that there are at least $t/3$ carries except with probability $O(\exp(-c t))$ for an absolute $c>0$. Also the probability that one of $m,m-1,\ldots,m-r+1$ is divisible by $p^{\lfloor t/10\rfloor+1}$ is at most $r(p^{-\lfloor t/10\rfloor-1}+1/V)$ by conditioning on $a$. Summed over $p\le Y$, these two errors and the total variation errors tend to zero: $t\gg_\eta\log X/\log\log X$ and $p^{-\lfloor t/10\rfloor-1}\le X^{-\eta/40}p^{1/10}$. At every remaining medium prime, (2) is at most $r/(p-1)+t/10<t/3$ by the choice of $P$. This proves (1) for all medium primes together.

Finally suppose $p>Y$. Then $p>r$, so at most one $m-s$, $0\le s<r$, is divisible by $p$. If its valuation is $d\ge1$, the bottom $d$ digits of $m$ have units digit $s$ and all remaining digits zero. If $a\bmod p>s$, the first position must generate a carry, and that carry must propagate through the next $d-1$ zero digits. Thus a failure of (1) implies $a\bmod p=i$, $b\bmod p=j$ for some $0\le i,j<r$ (there is no units carry, and $i+j=s$).

Fix $a$. At most $O(r\log X)$ primes divide one of $a-i$, $0\le i<r$. For each candidate $p>Y$, the chance that $p\mid b-j$ for some $0\le j<r$ is at most $r(1/Y+1/V)$, as $p\nmid B$. A union bound gives $O(r^2\log X(1/Y+1/V))=o(1)$. This completes the proof that a proportion $1-o(1)$ of the $UV$ pairs work. By injectivity and $\log n=\log X+O(1)$, the claimed count and lower limsup follow. The reverse inequality is Li's pointwise bound $g_2(n)\le\log_2 n+\log_2\log n+O(1)$. [Li, Theorem 1.2](https://arxiv.org/html/2606.23661v2#S1.SS1)

## More than a square root of the targets

Keep $a$, $r$ and $L$ as before. Now take $M=\lfloor(39/50)\log_3 X\rfloor$, $K=\lfloor(43/200)\log_5 X\rfloor$, and $B=3^M5^K$. Thus $X/B\asymp X^{1/200}$. Choose a residue $d\bmod B$ by specifying its last $M$ ternary digits and last $K$ quinary digits separately. In base three use digit frequencies $(.03,.18,.79)$. In base five use $(.01,.03,.08,.20,.68)$. Round counts down and allocate the bounded remainder to the last digit. The two conditions determine $d$ by the Chinese remainder theorem. Allow leading zeros. Take $0\le d<B$ and put $b=Bv+d$ with $X\le Bv<2X$. To keep $n\le4X$ take $a$ in $[X,3X/2]$ instead of $[X,2X]$; the earlier estimates hold on this proportional interval.

For a fixed $d$, the ternary digit sum of $b$ is the digit sum of the chosen ternary suffix plus $s_3(5^Kv+\lfloor d/3^M\rfloor)$. At five the corresponding higher part is $3^Mv+\lfloor d/5^K\rfloor$. Estimate (3) applies uniformly in these shifts. The mean digits of the two prescribed suffixes are $1.76$ and $3.51$, up to rounding. Therefore the leading coefficients of $s_3(b)$ and $s_5(b)$ in units of $\log_p X$ are $1+.78(.76)=1.5928$ and $2+.215(1.51)=2.32465$. These strictly exceed $\log_2 3$ and $\log_2 5$. At the other fixed odd primes (3) applies directly. The binary, medium-prime and large-prime arguments above use only the invertibility of $B$ at the prime in question and the fact that $V$ grows as a positive power of $X$. They hold uniformly in $d$; the total variation bound for the medium primes now uses $t=\lfloor\min(\eta,1/200)\log_p X/4\rfloor$, with the same replacement in the choice of $P$.

If $H_p$ denotes $-\sum q_i\log_p q_i$ for the displayed base-$p$ frequency vector, the multinomial coefficient and Stirling's formula give $3^{M H_3+O(\log M)}5^{K H_5+O(\log K)}$ choices of $d$. Averaging the uniform success probability first over $d,v$ and then over $u$ gives one fixed $a$ for which a proportion $1-o(1)$ of all these choices of $(d,v)$ succeed. They give distinct $b$ and hence distinct $n$. The exponent of $X$ in the resulting count tends to

$$1/200+(39/50)H_3+(43/200)H_5>11/20.$$

For example $H_3>.545$ and $H_5>.58$. These strict inequalities can also be checked with integers: for digit counts $c_i=100q_i$, one has $p^{100 H_p}=100^{100}/\prod_i c_i^{c_i}$. Thus the count is at least $X^{11/20}$ for every fixed $\epsilon>0$ and all sufficiently large $X$.

## The sharp worst-case coefficient for three factorials

For three factorials the preceding two-factor construction also determines an exact constant:

$$\liminf_{n\to\infty}\frac{g_3(n)}{\log_2 n}=1,\qquad
\lim_{j\to\infty}\frac{g_3(2^j-1)}{j}=1.$$

For the lower bound, whenever $m<n$ and $a!b!\mid m!$, one has $a!b!(n-m)!\mid n!$, since $\binom nm$ is an integer. The excess remains $a+b-m$. Take $X=n/5$. For any fixed $\epsilon>0$, the two-factor theorem gives at least one $m\in[X,4X]$ with $g_2(m)\ge(1-\epsilon)\log_2 m$ once $n$ is sufficiently large. Thus $g_3(n)\ge(1-\epsilon)\log_2 n-O(1)$ at **every** sufficiently large input.

For the reverse bound take $n=2^j-1$ and $r=g_3(n)$. Li's upper bound gives $r=O(j)$. Set $m=n+r$ and take any optimal triple of sum $m$. Its multinomial coefficient is divisible by $(n+1)\cdots(n+r)$. Adding three binary numbers produces at most two outgoing carries per column, counting the carry with its multiplicity. The leading column has no outgoing carry. For large $j$ we have $\lfloor\log_2 m\rfloor=j$, so the multinomial coefficient has at most $2j$ factors of two. On the other hand, the rising product has exactly $j+v_2((r-1)!)$ factors of two, because $v_2(2^j+t)=v_2(t)$ when $0<t<r<2^j$. Legendre's formula yields $r\le j+1+s_2(r-1)=j+O(\log j)$. This proves both limits. [Li, Theorem 1.2 and Lemma 3.2](https://arxiv.org/html/2606.23661v2#S3)

Consequently at the same inputs $2^j-1$ the two-factor excess is exactly one, while the three-factor excess divided by $j$ tends to one. The proof for two factorials at these inputs is the binary obstruction observed by Carnahan. [Two-factor classification](fixed-excess.md) · [Carnahan's argument](https://mathoverflow.net/questions/137920/how-ab-can-grow-when-ab-mid-n/138124#138124)
