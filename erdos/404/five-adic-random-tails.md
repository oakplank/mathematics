# A five-adic random model preserving the local factorial windows

Durfee proposes proving square-integrability for a random-unit model that retains the difficult local congruences of the factorials. Here is one such model at five. It keeps the full coefficient data in the windows of Theorem 11.45, through their covering demand. [Durfee, §§11.4, 11.5 and 11.7, fixed revision](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/note.md)

Write $v_n=v_5(n!)$ and fix
$$
d_n=\lceil n/8\rceil+4\lceil\log_5(5n)\rceil+1,\qquad
x_n=n!+5^{v_n+d_n}Z_n,
$$
where the $Z_n$ are independent Haar-uniform variables on $\mathbb Z_5$. All coefficients have their original valuations. Each unit part keeps at least $n/8$ of its actual base-five digits. All probabilities below that concern a fixed environment keep the values of the $x_n$ fixed and average over independent fair subset choices.

**Theorem.** For almost every environment and every fixed $N\ge1$, the distribution of $5^{-v_N}\sum_{n\ge N}\epsilon_n x_n$ has a square-integrable density relative to Haar measure. Its support has positive Haar measure.

**Proof.** Take two independent copies of the fair subset choices, using the same environment. The first differing bit $J$ satisfies $\mathbb P(J=j)=2^{-(j-N+1)}$ for $j\ge N$. Conditional on the bits, $J=j$, and the random variables $Z_i$ for $i\ne j$, the difference of the two series, after division by $5^{v_N}$, is a translate of $\pm 5^{v_j+d_j-v_N}Z_j$. Thus the conditional probability of a collision modulo $5^k$ is at most $5^{-\max(0,k-v_j-d_j+v_N)}$. If $C_k$ is the collision probability for a fixed environment times $5^k$, then
$$
\mathbb E C_k\le\sum_{j\ge N}2^{-(j-N+1)} 5^{v_j+d_j-v_N}<\infty,
$$
with a bound independent of $k$. Indeed $v_j\le j/4$, so the $j$th term is $O_N((j+1)^4(5^{3/8}/2)^j)$ and $5^3<2^8$. The variables $C_k$ are nondecreasing for each environment by Cauchy–Schwarz on the children of every residue class. Monotone convergence now gives $\sup_k C_k<\infty$ almost surely. The density on the level-$k$ residue classes is a Haar martingale with squared $L^2$ norm $C_k$. The $L^2$ martingale convergence theorem supplies the density of the limiting law, since the limiting density and the law have the same mass on every residue class. Its integral is one, so its support has positive Haar measure. Take the countable intersection over $N$.

**Which local data are preserved?** Fix positive integers $X,t,H$ with $5^t\mid X$ and $1\le H\le 5^{t-1}$. Write $B=X-H$, $c=v_5((H-1)!)$, and $M=t+c$. The covering window consists of the ratios $(B+i)!/B!$, $0\le i<H$, reduced modulo $5^M$. Since $B\ge4H$ and $X\le5B/4$, we have $c\le H/4\le B/16$ and $t\le\log_5(5B)$. Hence $d_n\ge M$ for every $B\le n<X$. We have $x_n/n!\in1+5^{d_n}\mathbb Z_5$, and the inverse of a unit congruent to one modulo $5^M$ is also congruent to one. It follows term by term that
$$
\frac{x_{B+i}}{x_B}\equiv\frac{(B+i)!}{B!}\pmod{5^M}\qquad(0\le i<H).
$$
This includes every $H=5^D$ with $D<t$, in particular the windows of length $5^{t-1}$ at the largest allowed demand. For individual five-term gate blocks, $H=5$ gives the result at depth $t\ge2$. For depth $t=1$ we need only one unit digit, which every coefficient retains. These are statements about all positive integer windows with the given lengths and moduli.

The model also preserves the cancellation near $-2$ in the four consecutive positions starting at $a$ through depth $3v_5(a+2)$. Indeed $x_{a+i}/x_a\equiv (a+i)!/a!\pmod{5^{3v_5(a+2)}}$ for $0\le i\le3$, since $a+2\le 5a$ and $d_{a+i}\ge3v_5(a+2)$. In particular the three-term word whose factorial ratio sum is $(a+2)^3$ retains its divisibility through that depth.

The independent random digits above these windows are the input to the collision proof. The genuine factorials satisfy every local congruence just used. Whether their unperturbed law at five has a square-integrable density remains open, as does the guarantee of any prescribed target in the support.
