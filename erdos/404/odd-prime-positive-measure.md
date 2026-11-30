# Positive measure for factorial cancellation at every odd prime

Jacob Branch (@oakplank), with proof development and checks by Codex. Research draft, 29 November 2026.

**Theorem.** For every odd prime $p$, the cancellation set $K_p$ has positive Haar measure in $\mathbb Z_p$. More precisely, the set of parameters admitting a zero with unit derivative has positive measure. Consequently there is a constant $b_p>0$ such that for every $G\ge1$, the natural density of positive integers $a$ with

$$f(a,p)\ge v_p(a!)+G$$

is at least $b_p$. One can take $b_p=\mu(K_p)$. There is also a single set of positive integers of natural density $b_p$ on which $f(a,p)-v_p(a!)-\log_p a$ tends to infinity as $a$ increases. The starting integer varies in this last assertion.

This gives a proof of Durfee's Conjecture 5.2. His alternate research note established the positive-measure theorem for the primes from 7 through 97. The proof here includes 3, 5 and the entire range above 97. Combined with the dyadic dimension theorem it also gives the dimension assertions in Conjecture 11.22. The question whether any fixed positive integer permits unlimited gain remains open. [Durfee, alternate note, Conjecture 5.2 and Theorems 11.14 and 12.1](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/note.md) · [Detailed proof of Durfee's survival criterion](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/data/round3/reports/R3M.md#L182-L199) · [Main note, Theorem 11.17 and Conjecture 11.22](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/note.md) · [Erdős #404](https://www.erdosproblems.com/404)

Kitamura supplied computational evidence for sustained cancellation at odd primes. Tao described how to extend a factorial sum in blocks. Durfee formulated the measure conjecture and proved the conditional survival theorem used below. Our addition is an estimate for each frequency level and a proof that it meets the starting condition of Durfee's theorem for every odd prime. [Kitamura's odd-prime computations](https://github.com/KitaKen1/erdos-404-odd-prime-landscape) · [Tao's comments on the problem](https://www.erdosproblems.com/forum/thread/404)

Write $\pi_i(x)=\prod_{t=1}^i(x+t)$, $V_i=v_p(\pi_i)$, $M_i=\max_{1\le t\le i}v_p(x+t)$ and $\alpha=1/(p-1)$. A word has value $1+\sum_{i\ge1}e_i\pi_i(x)$ with $e_i\in\{0,1\}$. The set $K_p$ consists of parameters where at least one word vanishes. A unit derivative means the derivative of that word at that parameter is nonzero modulo $p$. Constants throughout may depend on $p$. We use normalized Haar probability on $p\mathbb Z_p$ when estimating parameter exceptions. Changing to unconditioned Haar measure multiplies measures on this coset by $1/p$.

## 1. An estimate for one frequency level

Use the periodic mask of **individual positions** in the [odd-prime window theorem, §§4–6](odd-prime-dimension.md). If $\rho$ is the number of retained bits per position on average, put $\Delta=\rho\log_p2-\alpha>0$. Equation (3) of that proof bounds by $C p^{-c h}$ the measure of parameters allowing both a value and derivative zero modulo $p^h$ for any normalized signed difference after the first unequal bit. The union includes all allowed phases. It is a union of residue classes modulo $p^h$: both tests are congruences for integral polynomials.

At $x\in p\mathbb Z_p$ take a window of length $P$ divisible by $p$, with coefficients $\pi_0(x),\ldots,\pi_{P-1}(x)$. For either the fair independent masked bits or all fair independent bits, let $Q_k(x)$ be the probability that the sums of two independent copies agree modulo $p^k$. Put

$$B_k(x)=p^kQ_k(x)-p^{k-1}Q_{k-1}(x)\quad(k\ge1).$$

By finite Fourier inversion $B_k$ equals the sum of squared Fourier coefficients at characters of exact conductor $p^k$. Hence it is nonnegative. For every $x$ the full-bit value is at most the masked value: convolution with the omitted independent bits multiplies each Fourier coefficient by a number of modulus at most one.

**Shell estimate.** There are $b,C>0$ such that, uniformly in $P$ and $1\le k\le(\alpha+\Delta/4)P$,

$$\Pr_x\{B_k(x)>p^{-bk}\}\le C p^{-bk}. \tag{1}$$

It suffices to treat large $k$ and the masked law. Put $J=\lfloor k/(\alpha+\Delta/2)\rfloor<P$ and $h=\lfloor\eta k\rfloor$, where $\eta>0$ is fixed sufficiently small. Remove all $x$ for which any $v_p(x+i)>h$ with $1\le i\le J$, or any translated parameter $x+j$ with $0\le j\le J$ belongs to the signed exceptional set at threshold $h$. By the union bound the discarded measure is $O(p^{-b_1 k})$ for some $b_1>0$. The retained set is a union of balls modulo $p^{h+1}$. On each such ball $V_j$ is constant for $j\le J$ and $V_j\le\alpha j+h$. This last bound follows by counting at most $j/p^r+1$ multiples at each depth $1\le r\le h$. Consequently $d=k-V_j$ satisfies $d-1>2h+1$ for every $j\le J$ and all sufficiently large $k$.

Condition on both bit strings having their first disagreement at $j\le J$ and fix both strings. Their difference divided by $\pm\pi_j(x)$ is an allowed signed polynomial $F(x+j)$ with constant digit one. On a retained ball where $p^{d-1}\mid F(x+j)$ somewhere, the derivative at that point has valuation $\lambda<h$. For that ball the parameter masses passing depths $d$ and $d-1$ are in the exact ratio $1:p$. Indeed, on $x_0+p^{h+1}\mathbb Z_p$, the function $F(x+j)$ maps uniform Haar measure to uniform Haar measure on its image ball of depth $h+1+\lambda$. To see this, Taylor expand about the passing point and divide the increments by $p^{h+1+\lambda}$. The resulting map on the unit ball is a unit times its argument plus a $p^{-1}$-Lipschitz remainder. It is a bijective isometry by contraction. Both target depths exceed the image depth. If the first test passes nowhere, both masses are zero.

Thus the integral over the retained set of the signed difference $p^k{\bf1}_{v\ge k}-p^{k-1}{\bf1}_{v\ge k-1}$ for this pair of strings vanishes exactly. Average over the finitely many strings and sum over $j\le J$. The remaining pairs agree in all retained positions through $J$, an event of probability at most $2^{-\rho J+O_p(1)}$. Their contribution to the integral of $B_k$ is at most $p^k2^{-\rho J+O_p(1)}=O(p^{-b_2 k})$ for some $b_2>0$. Nonnegativity and Markov's inequality on the retained set give (1), after reducing $b$ and adding the discarded set.

As a consequence, for almost every parameter the ordinary infinite fair subsum law is absolutely continuous with a square-integrable density. For fixed $k$, once $v_p(P!)\ge k$, truncation at $P$ preserves all sums modulo $p^k$, so (1) applies to the infinite law. Borel–Cantelli gives $B_k\le p^{-bk}$ eventually almost surely. By Parseval and the $L^2$ martingale convergence theorem, $\sup_k p^kQ_k=1+\sum_k B_k<\infty$ gives the assertion. An arbitrary starting coset reduces to $p\mathbb Z_p$ by omitting at most $p-1$ initial positions, multiplying the remaining law by a nonzero scalar and convolving with the initial finite law. The exceptional negative integer parameters have measure zero. The fixed target needed for $K_p$ requires the additional argument below.

## 2. Conditions for two consecutive windows

Use Durfee's Proposition 11.13 and Theorem 11.14 from the alternate note. For times $n<N<N'$ put $D=V_N-V_n$ and $D'=V_{N'}-V_N$. On the composite window with parameter $x+n$ the quantity used in that proposition is

$$\varepsilon([n,N),[N,N'))=\sum_{D<k\le D+D'}B_k(x+n). \tag{2}$$

The conditions for the proposition are $M_{N'}<V_n$ and $D+D'\le V_n-M_{N'}$. Take $n_0$ a large multiple of $p$ and $n_{i+1}$ the least multiple of $p$ at least $6n_i/5$. Thus $N/n\to6/5$ and $N'/n\to36/25$ uniformly along the sequence as $n_0\to\infty$. All normalized block starts lie in $p\mathbb Z_p$ when $x$ does.

Put $P=N'-n$. Outside a set of measure $O(n p^{-\theta n})$ we have $M_{N'}\le\theta n$, for any fixed $\theta>0$. There,

$$D+D'\le\alpha P+\theta n,\qquad V_n\ge v_p(n!)\ge\alpha n-O_p(\log n).$$

Choose $\theta>0$ small enough that the linear conditions hold and $D+D'\le(\alpha+\Delta/4)P$ at all large $n$. Also $D\ge v_p((N-n)!)\ge c_1n$ for some $c_1>0$. All these constants are independent of the stage. Apply (1) to each *deterministic* integer $c_1n<k\le(\alpha+\Delta/4)P$, allowing an endpoint rounding of one. Translation by $n$ preserves the parameter distribution on the coset. Outside a set of measure $O(p^{-c_2 n})$, (2) is bounded by $p^{-c_2 n}$ for a fixed small $c_2>0$. This accounts for both the variable endpoints in (2) and the linear conditions.

Choose the allowed error for this pair to be $p^{-c_2 n}$, reducing the constant if necessary. The union $\mathcal B$ of bad events over all future pairs has measure at most $p^{-c_3 n_0}$ for some $c_3>0$, since the times grow geometrically. The product of one plus the allowed errors is at most two for sufficiently large $n_0$.

## 3. Choosing an initial atom

The initial cost in Theorem 11.14 is $1+\chi^2_0=p^{D_0}Q_{D_0}$ for the *first single window*, where $D_0=V_{n_1}-V_{n_0}$. Fix $0<\xi<c_3/4$. The same maximum-valuation bound gives $D_0\le(\alpha+\Delta/4)(n_1-n_0)$, apart from an exponentially small set, after reducing $\theta$ if needed. Require also $M_{n_1}\le\theta n_0$ here. Apply (1) on the single window for $k\ge\lceil\xi n_0\rceil$ up to this deterministic upper bound. Except on a set of measure $O(p^{-c_4n_0})$ with $c_4=c_4(\xi)>0$, the high shells have total at most one. The lower shells have total at most $p^{\lceil\xi n_0\rceil}$ by telescoping and $Q_k\le1$. Therefore

$$1+\chi^2_0\le 2p^{\lceil\xi n_0\rceil}. \tag{3}$$

It remains to find many initial atoms with a surviving prefix of unit derivative. The word $F_0=1+\pi_{p-1}+\pi_p$ has a root $z_0\equiv0\bmod p$ with unit derivative. Indeed $(p-1)!\equiv-1$ by Wilson's theorem, $\pi'_{p-1}(0)\equiv (p-1)!\sum_{i=1}^{p-1}i^{-1}\equiv0$, and $\pi'_p(0)\equiv-1\bmod p$. Hensel gives the root. It differs from $-2$ for odd $p$.

The code in the proof of Durfee's main-branch Theorem 11.17 preserves the derivative valuation of its seed and can stay inside its residue class. By the [full window-dimension bound](odd-prime-dimension.md), for every $s<1$ it gives a compact subset of unit-slope roots in $p\mathbb Z_p$ of dimension strictly above $s$. By Frostman's lemma there is a probability $\sigma_s$ supported there with mass at most $C_s p^{-s j}$ on every ball of depth $j$. This use of the code's preserved slope is essential.

Write $n=n_0$. With $\sigma_s$-mass $1-o(1)$ we have $M_n\le\theta n$: the complement is covered by at most $n$ balls of depth $\lfloor\theta n\rfloor$. For each root $z$ in the retained subset the prefix through position $n-1$ survives modulo $p^{V_n(z)}$, since all later terms contain $\pi_n(z)$. Its derivative remains a unit, because for large $n$ each derivative of a term from position $n$ onward is divisible by $p$. The atom $z+p^{V_n(z)}\mathbb Z_p$ has the same $V_n$ and the same surviving unit-slope prefix throughout: $V_n\ge v_p(n!)>M_n$. Distinct such atoms are disjoint.

Let $T=\lceil(\alpha+\theta)n\rceil$. Every nonempty depth-$T$ ball intersecting the retained roots lies inside one of their atoms, since $V_n\le\alpha n+\theta n$. At least $(1-o(1))p^{sT}/C_s$ such smaller balls are needed. The union of the viable atoms therefore has Haar measure at least $c_s p^{-(1-s)T}$. Choose $s<1$ so close to one that $(1-s)(\alpha+\theta)<\min(c_4/2,c_3/4)$.

Remove atoms on which the initial valuation requirements or (3) fail. This removes only exponentially small mass as estimated above: at a good point all $v_p(x+i)$ up to $n_1$ are below $V_n$, and $D_0<V_n$. Both $D_0$ and the first window residues modulo $p^{D_0}$ are therefore constant on its entire atom. We also have $D_0\le V_n-M_{n_1}$ there by our choice of $\theta$. Consequently the remaining union $U$ of admissible atoms has measure at least $p^{-c_3 n/3}$ for all sufficiently large $n$.

By averaging $\mu(\mathcal B\cap U)$ over these atoms there exists one, $A$, with $\mu_A(\mathcal B)\le p^{-2c_3n/3}$ up to a fixed harmless factor from measure normalization. Durfee's product $\Pi_A$ is at most $4p^{\lceil\xi n\rceil}$ by (3). For sufficiently large $n$ we have $\Pi_A\mu_A(\mathcal B)<1$. His Theorem 11.14 now gives positive Haar measure for the surviving unit-slope population in $A$. The surviving branch gives an infinite word of unit derivative by compactness. This proves the theorem.

Finally put $E_G=\{x:\text{some finite word vanishes modulo }p^G\}$. This is a union of residue classes modulo $p^G$. Terms past any $j$ with $v_p(j!)\ge G$ disappear uniformly in $x$. For an ordinary positive $a$ the value of the word multiplied by $a!$ is the factorial sum, so the natural density of qualifying starts is exactly $\mu(E_G)$. The sets $E_G$ decrease to $K_p$: at a point surviving every level the nonempty closed sets of binary words witnessing each level are nested in the compact space $\{0,1\}^{\mathbb N}$. Thus the finite-depth densities decrease to $\mu(K_p)>0$.

## 4. A divisibility target that grows with the integer

Put $g(a)=f(a,p)-v_p(a!)$, $b=\mu(K_p)$ and $\delta_G=\mu(E_G)$. For each fixed nonnegative integer $C$, the set

$$A_C=\{a\ge1:g(a)\ge \lfloor\log_p a\rfloor+C\}$$

has natural density exactly $b$. With $C=1$, the required number of extra factors of $p$ is the number of base-$p$ digits in $a$. For instance, $3$ has two ternary digits. Starting at $3!$, the sum $3!+5!+8!=27\cdot1498$ gains two factors of $3$ beyond the one in $3!$.

Fix a depth $H$. Apart from finitely many early starts, $A_C$ lies in $E_H$, so its upper density is at most $\delta_H$. At an integer cutoff $X$, set $G=\lfloor\log_p X\rfloor+C$. Every positive integer in $E_G$ up to $X$ belongs to $A_C$. For large $X$ we have $G\ge H$. In each full period of length $p^G$, exactly $p^G(\delta_H-\delta_G)$ classes lie in $E_H\setminus E_G$. The count through $X$, including the last incomplete period, is at most

$$ (X+p^G)(\delta_H-\delta_G)\le X(1+p^C)(\delta_H-b). $$

The lower density is therefore at least $\delta_H-(1+p^C)(\delta_H-b)$. Sending $H$ to infinity gives the claim at every sequence of cutoffs.

There is even one set $B$ of density $b$ on which $g(a)-\log_p a\to+\infty$. Choose increasing integers $N_j$ so that $|A_j\cap[1,X]|/X\ge b-1/j$ for all $X\ge N_j$. In $[N_j,N_{j+1})$ take the members of $A_j$ as $B$. At any cutoff in that interval, $B$ contains every member of $A_j$ between $N_1$ and the cutoff because the sets $A_j$ are nested. Also $B$ eventually lies in every fixed $A_j$. These bounds give density $b$, and the excess over $\log_p a$ is at least $j-1$ in the $j$th interval.

To see why positive measure alone cannot produce a single positive integer start, remove the ball $j+p^{j+2}\mathbb Z_p$ for each positive integer $j$. The closed set left over misses every positive integer. The total measure removed is at most $\sum_{j\ge1}p^{-j-2}=1/(p^2(p-1))$. Establishing that the particular set $K_p$ contains a positive integer requires a further property of factorial sums.

**Verification scope.** The [window proof](odd-prime-dimension.md) gives the bounds for every prime using two counting arguments and finite arithmetic. [Lean verifies the one-in-$p$ lift](OddShellLift.lean). On an integer polynomial's regular parent class, every representative passes the old depth, and exactly one residue class of next digits passes the new depth. The [shell checker](check_odd_shell.py) replays the cancellation on residue balls, compares the full and masked Fourier sums and tests the seed congruences. Removing the slope condition produces a double root where cancellation fails. The global measure theorem uses the written argument and Durfee's cited survival criterion. It awaits external review.
