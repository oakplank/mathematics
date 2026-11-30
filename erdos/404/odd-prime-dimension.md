# A sparse code for odd-prime factorial windows

Jacob Branch (@oakplank), with proof development and checks by Codex. Research draft, 29 November 2026.

Let $p$ be a fixed odd prime, $\alpha=1/(p-1)$, $v=v_p$ and $\pi_i(X)=\prod_{s=1}^i(X+s)$ with $\pi_0=1$. Write $K_p$ for the set of $x\in\mathbb Z_p$ such that $1+\sum_{i\ge1}e_i\pi_i(x)=0$ for some binary digits.

**Theorem.** For every odd prime $p$, $\dim_H K_p=1$. The proof gives $1-D_p(w,2wp)=O_p(\log(w+2)/w)$ when $p\nmid w$. Here $D_p$ is Durfee's window count defined below. This proves the odd-prime part of his Conjecture 11.22. The alternate branch of his note already proves positive Haar measure for the primes from 7 through 97. Our proof also covers those primes and does not use this measure result. A separate argument proves the dyadic case. [Main research note, Theorem 11.17 and Conjecture 11.22](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/note.md) · [Alternate research note, Theorem 12.1](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/note.md) · [Dyadic proof](dimension-one.md)

## 1. A finite code criterion

The following codes depend only on the positions. At a parameter $x\in p\mathbb Z_p$, split the coefficient positions into aligned gates of length $p$, beginning at indices $0,p,2p,\dots$. Choose a periodic list of gate designs. Each gate contains disjoint nonempty groups of positions. A binary choice switches on all coefficients of a group, or switches them all off. Every unused position is zero. Groups can be ordered by their least position, even if their positions interlace. Let $\rho$ be the mean number of independent groups per ordinary position.

In a difference of two codes each group takes a common sign in $\{-1,0,1\}$. For a consecutive run of complete gates beginning at $i$ and ending just before $j$, fix the previous digits and require the sum to equal some target modulo $p^{v(\pi_j(x))}$. Suppose that the number of signed choices in the run obeys the uniform bound
$$ C_p p^{\gamma(j-i)},\qquad \gamma<\alpha,\qquad \rho\log_p2>\alpha. \tag{1} $$
This bound is required only when $\pi_j(x)\ne0$. In using the criterion one may instead check a branching bound per gate, modulo the jump of that gate, uniform in its target and its starting unit. Multiplying these maxima gives the required run bound. All subsequent complete-gate counts then hold after a change of phase and an index shift, provided that aligned gates still start where the argument plus index is zero modulo $p$.

Under (1), if $P=wp$, $p\nmid w$ and the truncation depth is $K=2P$, then
$$ 1-D_p(w,2wp)=O_p(\log(P+2)/P),\qquad \dim_H K_p=1. \tag{2} $$
Here $D_p$ counts all binary subsets, so any restricted code supplies a lower bound.

## 2. Parameters admitting an almost stationary signed word

After the first unequal ordinary bit in two codes, divide the polynomial difference by that signed coefficient $\pm\pi_j(X)$ and write $y=X+j$. The resulting signed polynomial $F(y)$ has constant term one in the rising-factorial basis. Away from its first partial gate, it follows the translated signed gate design, with the same grouping. There are finitely many phases. For each, restrict $y$ to the residue modulo $p$ consistent with its phase. Allow arbitrary ordinary signs in the initial partial gate. End each word at a complete gate boundary and pad it by zeros. This includes every difference from a length-$wp$ window, since that window ends at an original gate boundary. We prove that for some $c_p,C_p>0$
$$
\mu\{y:\ \exists F,\quad v(F(y)),v(F'(y))\ge H\}\le C_p p^{-c_pH}. \tag{3}
$$
The measure here is Haar probability on $\mathbb Z_p$ and the union includes every allowed phase.

Here are the details of the parameter count. Write $F^{[a]}$ for its $a$th Taylor coefficient. For each fixed $k\ge2$ there are $\eta>0$, $c>0$ depending on $p,k$ and the code such that, at each integer $0\le u\le\eta D$,
$$
\mu\{y:\ \exists F,\quad v(F^{[a]}(y))\ge D\ (0\le a<k),\
v(kF^{[k]}(y))\le u\}\ll p^{-cD}. \tag{4}
$$
Set $A=C_{p,k}\log(D+2)$ rounded up and $t_n=\lfloor\alpha n\rfloor-A$. The first $k$ Hasse derivatives and the value of every term from index $n$ onward have valuation at least $t_n$ for $n\le D$. Indeed each Taylor monomial deletes at most $k$ factors from a string of consecutive factors. At level $p^r$ this leaves at least $\lfloor j/p^r\rfloor-k$ multiples. Summing over $r\le\log_p j$ gives $\alpha j-O_{p,k}(\log(j+2))$, also for all $j>D$. Take $b=\lfloor\eta D\rfloor$ and discard the parameters for which $v(y+i)>b$ at any $1\le i\le D$. Their mass is at most $Dp^{-b-1}$. On the rest, $V_i=v(\pi_i(y))\le\alpha i+b$ for $i\le D$ by summing the upper counts $i/p^r+1$.

Put $\Delta=\alpha-\gamma>0$. Choose a fixed $M$ large enough that $r=(2/3)^M$ satisfies $2r<\Delta(1-r)/4$. With $q=\lfloor D/3^M\rfloor$ use $n_l=2^{M-l}3^lq$, $0\le l\le M$. Each successor $N$ of $n$ equals $3n/2$. The endpoints satisfy $n_0/D\to r$ and $n_M/D\to1$. Choose $\eta$ sufficiently small after $M$ is fixed. Then $t_{n_0}>b+u+2$, $N-n$ exceeds $2(A+b+2)/\alpha+2p$, and $2t_n\ge t_N$, for all sufficiently large $D$.

Count qualifying length-$n$ prefixes ($0,\dots,n-1$), with $D$ replaced by $t_n$ and the same cap $u$. They are constant on balls of depth $t_n$. Truncation preserves the required valuations, including that of the capped derivative. If truncation cuts a group, one may allow every pattern in each partially met gate, at a cost bounded in terms of $p$ per step. The number of ordinary signed prefixes at the first level is at most $3^{n_0}\le p^{n_0}$. For a qualifying parent on a retained parameter ball choose a representative $y_0$. For every candidate extension $Q$, its derivative vanishes modulo $p^{t_n}$ there. Its value is constant modulo $p^{t_N}$ throughout the ball by Taylor expansion.

To count extensions at this fixed representative, use each complete gate between $n$ and $\lfloor(t_N-b)/\alpha\rfloor$. Its ending valuation is at most $t_N$, so the necessary value test is covered by (1). Partial gates and the remaining untested segment contain $O_p(A+b+1)$ positions. Even if these positions are unrestricted, the number of candidates is at most
$$p^{\gamma(N-n)+O_p(A+b+1)}.$$
The retained parameter set is already measurable at the first grid level. The multiplication of the gate bounds uses congruences at the successive gate boundaries; digits from earlier partial gates are fixed first and digits after the last covered gate disappear at that boundary.

Each candidate inherits $v(kQ^{[k]}(y_0))\le u$. On $y=y_0+p^{t_n}z$, its $(k-1)$st Taylor coefficient equals $Q^{[k-1]}(y_0)+p^{t_n}z\,kQ^{[k]}(y_0)$ modulo $p^{t_N}$. Therefore the relative Haar measure satisfying the next derivative condition is at most $p^{-(t_N-t_n)+u}$. The integrated number of qualifying children per parent is at most $p^{-\Delta(N-n)+O_p(A+b+1)+u}$. Multiplication over the fixed $M$ stages bounds the final count in expectation by
$$p^{n_0-\Delta(n_M-n_0)+O_{p,k}(M(A+b+1))+Mu}.$$
Choose $\eta$ small enough that the terms involving $\eta D$ use at most $\Delta(1-r)D/4$. The exponent is negative by a fixed multiple of $D$. The discarded mass is exponentially small as well. This proves (4).

For every residue of $y$ choose $s\in\{3,\ldots,p+2\}$ with $y\equiv -s\bmod p$. At $-s$ our polynomial has value $1$ modulo $s-1$, since every nonconstant term contains $1-s$. Its real absolute value is at most $1+\sum_{i=1}^{s-1}(s-1)!/(s-i-1)!$. Hence $v(F(-s))\le R_p$ for some integer $R_p$ uniform in the word and the phase. In the Taylor expansion from $y$ all terms of order greater than $R_p$ vanish modulo $p^{R_p+1}$. Thus at least one of $F^{[0]},\ldots,F^{[R_p]}$ has valuation at most $R_p$. Take $R_p\ge2$. To prove (3), begin with $v(F),v(F')\ge H$. At stage $k=2,\dots,R_p$ apply (4) at the current threshold $D$ and cap $\lfloor\eta D\rfloor$. If the cap fails, then $v(F^{[k]})\ge\lfloor\eta D/2\rfloor$ for all large $D$, absorbing the fixed $v(k)$. Continue with this smaller threshold. There are only $R_p-1$ stages, so every threshold remains a fixed positive multiple of $H$ up to rounding. Failing every cap violates the bound at $-s$. A finite union proves (3).

## 3. Collision bound and full dimension

Take $x$ uniformly in $p\mathbb Z_p$, and retain only groups wholly contained in the length-$P$ window. For two independent, uniformly chosen codes let $a_P(x)$ be their collision probability modulo $p^{\min(2P,V_P(x))}$. Discard any $x$ where $v(x+i)>P$ for some $1\le i\le P$, or some translate $x+j$ belongs to (3) at threshold $h=\lceil C\log(P+2)\rceil$ for $0\le j<P$. Their conditional measure is $O_p(P^{-3})$ by choosing $C$ large. For every retained $x$, $V_P\le\alpha P+P\le2P$, so the collision is tested at $V_P$.

The event that the first unequal ordinary bit is at $j$ has probability at most $2^{-\rho j+O_p(1)}$. Indeed every group with its least position before $j$ had to agree, and the count of such groups differs from $\rho j$ by $O_p(1)$ by periodicity. The event and the law of the normalized signed $F$ depend only on the two codes. If their sums collide, then
$$ v(F(x+j))\ge V_P(x)-V_j(x)\ge v((P-j)!)\ge \alpha(P-j)-O_p(\log(P+2)). $$
For $j\le P-C_1h$ denote the last lower bound, rounded down, by $d_j$ and take $C_1$ so that $d_j>2h$. The good parameter condition forces $v(F'(x+j))<h$. Strong Hensel lifting confines these parameters to at most $P$ balls of depth $d_j-h$ because $F$ is a nonzero polynomial of degree at most $P$. Averaging over the later digits and summing yields a bound for the integral of $a_P$ over the good set of
$$
O_p(P)\sum_{j\le P-C_1h}2^{-\rho j+O_p(1)} p^{-d_j+h}
+2^{-\rho(P-C_1h)+O_p(1)}
\ \le\ P^{O_p(1)}p^{-\alpha P}.
$$
The last summand includes codes that agree throughout the window. The strict entropy inequality in (1) makes the early terms summable after extracting $p^{-\alpha P}$. By Markov, except on a set of measure $O_p(P^{-2})$, the collision probability is at most $P^{O_p(1)}p^{-\alpha P}$. Cauchy–Schwarz now gives at least $p^{\alpha P}/P^{O_p(1)}$ represented residues for the restricted code there.

The number of all represented residues is Durfee's $N_{w,2P}$, and $D_p(w,2P)$ is the mean of $\log_pN_{w,2P}$ divided by $\alpha P$. Even on the exceptional set $\log_pN\ge0$. On the other hand $\log_pN\le V_P$, whose mean on $p\mathbb Z_p$ is exactly $\alpha P$ when $p\mid P$: only the $P/p$ factors at multiples of $p$ have nonzero valuation and each has mean $1+\alpha$. This proves the window estimate in (2). Durfee's Theorem 11.17 and its Corollary 11.20 imply $\dim_H K_p\ge\sup_{p\nmid w,K}D_p(w,K)=1$. The ambient space supplies the opposite bound. Full dimension alone does not determine whether $K_p$ contains a positive integer.

## 4. The concrete gates at 3 and 5

For $p=3$, keep the first two entries of every three-position gate and include its third entry on every other gate. Every retained entry is its own group. Hence $\rho=5/6$ and $2^{5/6}>3^{1/2}$ because $32>27$. Let $J=v(x+i+3)$ for a gate starting at $i$. After dividing by $\pi_i(x)$ its coefficients are $1,-2,2\bmod 3^J$. In a two-entry gate at most three signed patterns hit any target because the first two units are $1,1\bmod3$. In a full gate with $J=1$ the maximum is nine. In a full gate with $J\ge2$, the multiplicities modulo nine for the targets $0,\ldots,8$ are $(3,5,2,3,2,2,3,2,5)$. The maximum is five. Of any six consecutive gates three use two entries, two are full with $J=1$, and one is full with $J\ge2$, since every third gate has $J\ge2$. Thus 18 positions cost at most $3^3\cdot9^2\cdot5=10935<3^9=19683$, proving $\gamma<1/2$.

For $p=5$, retain just the first three positions of each gate. Then $\rho=3/5$ and $2^{3/5}>5^{1/4}$ since $2^{12}>5^5$. The normalized coefficients modulo five are $1,1,2$. Their 27 signed sums have multiplicities $(5,5,6,6,5)$, so at every gate at most six patterns pass. Since $6^4<5^5$, the exponent $\gamma=(\log_5 6)/5$ is strictly less than $1/4$. Both examples satisfy (1).

## 5. Two runs of factorials for large primes

Write $m$ for the smallest integer with $2^{m(p-1)}>p^p$. We seek $m$ positions in $0,\ldots,p-1$ whose normalized signed sums modulo $p$ hit each target fewer than $p$ times. Keeping these same positions in each gate then gives both strict inequalities in (1). The normalized units in a gate are exactly $0!,1!,\ldots,(p-1)!\bmod p$.

For a length-$h$ run starting at $t$, let $c_t(a)$ count the signed sums equal to $a\bmod p$. Its energy $\sum_a c_t(a)^2$ counts ordered pairs of equal signed sums. For two unequal digit strings, divide their difference by $t!$, which is a unit. The result as a function of $t$ is a nonzero polynomial of degree at most $h-1$. Indeed the $\pi_i$ are monic of distinct degrees, and the leading nonzero digit difference is one of $\pm1,\pm2$, all nonzero modulo $p$. This pair contributes at most $h-1$ collisions among any set of allowed starts. Averaging over $L$ such starts gives a run with energy at most
$$E(h,L)=3^h+(h-1)(9^h-3^h)/L.$$

Choose $u=\lfloor m/2\rfloor$, $h=\lceil m/2\rceil$. First choose a good length-$u$ run among $L_1=p-u+1$ starts. A second run of length $h$ has at least $L_2=p-u-2h+2$ starts disjoint from the first. Select a good one there if $L_2>0$. The count of signed patterns giving a target $a$ in their union is $\sum_b c_1(b)c_2(a-b)$. Cauchy–Schwarz bounds it by $\sqrt{E(u,L_1)E(h,L_2)}$. In particular a gate exists whenever
$$ E(u,L_1)E(h,L_2)<p^2. \tag{5} $$

Here is an explicit range for (5). Set $B=65536$ and suppose $p\ge B$. We have $2^m\le2p^{p/(p-1)}\le 2.1p$, since $\log p/(p-1)$ decreases and $\log B/(B-1)<\log(21/20)$. Write $T=3^{m/2}$ and $a=T/p$. From $3^5<4^4$ and $5^5(21/10)^4<B$,
$$a\le(2.1p)^{4/5}/p\le\tfrac15 (B/p)^{1/5}.$$
Both $L_i$ are at least $0.9p$ since $m\le\log_2p+2$. Also $3^h\le\sqrt3\,T<2T$. Factoring the two energies in (5) gives
$$\frac{\sqrt{E(u,L_1)E(h,L_2)}}{p}
\le a+\frac{2(h-1)}{0.9}a^2
\le \tfrac15+\frac{17}{0.9\cdot25}<1.$$
For the last bound use $2(h-1)\le\log_2p+1$ and the decrease of $(\log_2p+1)(B/p)^{2/5}$ for $p\ge B$. This proves (1) for every prime in the infinite range.

## 6. Exact finite check

For every prime $7\le p<65536$ test (5) after clearing the positive denominators. Exactly 6,446 primes satisfy it. For the remaining 93, whose largest is 1,163, use the first $m$ positions at each gate with four exceptions:

| Prime | Designs on successive gates, repeated periodically |
|---|---|
| 7 | $(0,2,4)$ and $(0,1,2,4)$ |
| 13 | $(0,1,3,7)$ and $(0,1,5,6,7)$ |
| 29 | $(0,1,2,3,8,9)$ |
| 31 | $(2,3,4,7,9,12)$ |

For a design, start with $c(0)=1$ and $c(r)=0$ elsewhere, then replace $c(r)$ by $c(r)+c(r+j!)+c(r-j!)$ simultaneously at each retained position $j$, with indices in $\mathbb Z/p\mathbb Z$. Write $M_i=\max c$ for each design $i$ in a period of length $d$, and $s$ for the total number of positions retained in the period. The exact integer tests $(\prod_i M_i)^{p-1}<p^{pd}<2^{s(p-1)}$ pass for all 93 primes. Partial periods change the bound for a run by at most a fixed factor, as required in (1). Along with Section 4, this completes every prime below $B$.

The checker uses a prime sieve, integer products, and integer powers. It also checks 692 aligned gates at 3 and 5 and 1,206 individual signed anchor values. [Exact checker](check_odd_prime_dimension.py)

A second verifier uses explicit masks for all 561 primes from 7 through 4095. From 4096 through 65535 the bit count $m$ lies between 13 and 17. For each fixed $m$, both energies in (5) decrease with $p$ and $p\ge\lfloor 2^{m-1}(20/21)\rfloor$. The verifier checks (5) at each of these five lower endpoints with rational arithmetic. [Independent finite-range check](check_all_prime_codes.py)

## 7. The actual factorial subsum law

Fix $N\ge1$ and let $X=\sum_{n\ge N} e_n n!$ under independent fair binary choices. For an independent copy $X'$ set $C_k=p^k\Pr(v(X-X')\ge k)$. For every odd prime,
$$\log_p C_k=O_{p,N}\!\left(\frac{k\log\log(k+4)}{\log(k+2)}\right).$$
In particular this law and its support have full lower correlation dimension and full Hausdorff dimension, respectively.

For a length-$P$ block starting at $a!$ with $p\mid a$, use the singleton masks constructed in Sections 4–6. Let $q_P(a)$ be the collision probability of its full binary law at relative depth $\min(2P,v((a+P)!/a!))$. The full law is the convolution of the masked law with the independent contribution of unused bits, so $q_P(a)\le a_P(a)$ by Cauchy–Schwarz on translates. Section 3 bounds the mean of $-\log_p q_P(a)$ over $a\in p\mathbb Z_p$ below by $\alpha P-O_p(\log(P+2))$. Both probabilities depend only on $a\bmod p^{2P}$. A block difference hits an arbitrary residue with probability at most its collision probability, again by Cauchy–Schwarz on the two translates of the one-copy law.

Choose a multiple of $p$ at least $N$ to begin the blocks, and choose $P=wp$ with $p\nmid w$. A collision at a block-boundary depth $v(b!)$ requires every preceding block to hit a prescribed residue at its relative depth, conditioned on the earlier bits. Its probability is at most the product of the $q_P(a)$ over those blocks. Their starting classes run through every multiple of $p$ modulo $p^{2P}$ after $p^{2P-1}$ blocks. Use the largest grid boundary $b\le(p-1)k$, so that $v(b!)\le k$ and the blocks cover $(p-1)k-O_{p,N}(P)$ positions. A final incomplete period loses at most $O_p(Pp^{2P})$ from the lower bound on the sum of exponents. Therefore
$$ \log_p C_k\le O_{p,N}(P)+O_p(k\log(P+2)/P)+O_p(Pp^{2P}). $$
Take $P$ within $2p$ below $(\log_p k)/4$ for large $k$. Since $C_k\ge1$, the collision probability is $p^{-k+o(k)}$. Its $s$-energy is finite for $s<1$, giving the Hausdorff dimension assertion. This still permits either a bounded or an unbounded sequence $C_k$, the distinction posed by Durfee's Conjecture 11.44.
