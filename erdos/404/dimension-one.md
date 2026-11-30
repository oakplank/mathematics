# The dyadic cancellation set has Hausdorff dimension one

Jacob Branch (@oakplank), with proof development and checks by Codex. Research draft, 29 November 2026.

Let $\pi_j(X)=\prod_{i=1}^j(X+i)$, including $\pi_0=1$, and let
$$
K_2=\{x\in\mathbb Z_2:\ 1+\sum_{j\ge1}e_j\pi_j(x)=0
\text{ for some }e_j\in\{0,1\}\}.
$$
Write $v=v_2$, with $v(0)=\infty$, and write $\mu$ for Haar probability on $\mathbb Z_2$.

**Theorem.** $\dim_H K_2=1$. In Durfee's notation $1-D_2(w,6w)=O(\log(w+2)/w)$ as $w\to\infty$ through odd integers. This implies both dyadic assertions of his Conjecture 11.22. The known equality $\mu(K_2)=0$ remains compatible with this dimension. The proof does not decide whether $K_2$ contains any positive integer. [Durfee, Theorem 11.17 and Conjecture 11.22](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/note.md) · [Durfee, alternate branch](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/note.md)

Two different subsets give a signed difference. The proof counts the signed words simultaneously close to a zero and close to a stationary point. The two terms at each attained valuation have opposite coefficients at the next jump. Counting their nine ordered digit choices gives just enough saving for **all** signed words, without weighting the words by probability. Lean checks the two residue multiplicity bounds behind this count and the strict numerical inequality for their exponent. The remainder of the proof is written below. [Lean source](SignedPairs.lean)

## 1. A local count for signed digits

The signed digits below range over $\{-1,0,1\}$. The constant digit of a signed polynomial $F=1+\sum_{j\ge1}d_j\pi_j$ is fixed at one. All words in the counting arguments are finite and padded by zeros.

Fix an even $y\in\mathbb Z_2$ for which $\pi_D(y)\ne0$, and put $V_j=v(\pi_j(y))$. For even $i$ the pair of coefficients $\pi_i,\pi_{i+1}$ has the same valuation. Put $J=v(y+i+2)\ge1$, so $V_{i+2}=V_i+J$. Modulo $2^J$ we have $y+i+1\equiv-1$. Given all earlier digits and a target modulo $2^{V_{i+2}}$, the signed digits $(d_i,d_{i+1})$ can therefore meet it in at most five ways if $J=1$, and at most three ways if $J\ge2$. Indeed, after removing the earlier sum and dividing by $\pi_i$, they must give a prescribed value of $d_i-d_{i+1}\bmod 2^J$. The multiplicities of the differences $-2,-1,0,1,2$ are $1,2,3,2,1$. Later terms disappear modulo $2^{V_{i+2}}$.

The values $J=1$ and $J\ge2$ alternate on successive even $i$. Thus a consecutive run of $p$ such pairs permits at most $\sqrt{5/3}\,15^{p/2}$ choices meeting a specified target through the end of the run. This is a bound on a branching count: previous choices can change the next required residue, but the maximum applies for every residue. Per digit, the exponent is
$$
\gamma=\tfrac14\log_2 15 < 1-\tfrac1{64}.
$$
For example $15^{16}<2^{63}$. The strict inequality $\gamma<1$ supplies the saving below.

## 2. Words with a high value valuation and a high derivative valuation

We prove that for absolute constants $c,C>0$ and every sufficiently large integer $H$,
$$
\mu\{y:\exists F,\ v(F(y))\ge H,\ v(F'(y))\ge H\}\le C\,2^{-cH}. \tag{1}
$$
This concerns existence over all signed words. Odd $y$ give odd values and can be discarded.

Write $F^{[i]}(y)$ for the coefficient of $z^i$ in $F(y+z)$. We first show the following bound for any $k\in\{2,3,4\}$, any sufficiently large $D$, and any $0\le u\le D/2^{20}$:
$$
\mu\{y:\exists F,\ v(F^{[i]}(y))\ge D\ (0\le i<k),\
v(kF^{[k]}(y))\le u\}\ll 2^{-D/2^{21}}. \tag{2}
$$

Set $A=\lceil8\log_2(D+2)\rceil+10$ and $t_n=n-A$. For $n\le D$ and $n\le j$, the first four Hasse derivatives of $\pi_j$ and $\pi_j$ itself have valuation at least $t_n$. Deleting at most four factors leaves at least $\lfloor j/2^a\rfloor-4$ factors divisible by $2^a$ for $1\le a\le\lfloor\log_2j\rfloor$. Summation gives at least $j-s_2(j)-4\lfloor\log_2j\rfloor$. For $j>D$ use monotonicity of $j-5\log_2(j+2)$ at large $j$. Here $s_2$ is the binary digit sum.

Let $q=\lfloor D/3^{16}\rfloor$, and put $n_l=2^{16-l}3^l q$, $0\le l\le16$. Thus $n_{16}\le D$, $n_{16}/D\to1$, $n_0/D\to(2/3)^{16}$, and each next length is $N=3n/2$. Set $b=\lfloor D/2^{20}\rfloor$. Discard points with $v(y+i)>b$ for some $1\le i\le D$. They have mass at most $D2^{-b-1}$. The remaining set is a union of balls modulo $2^{b+1}$. On this set $V_j\le j+b$ for $j\le D$, by counting multiples of the powers $2,\ldots,2^b$ in the first $j$ factors.

Count prefixes with indices $0,\ldots,n-1$ satisfying the hypotheses inside (2) with $D$ replaced by $t_n$ and the same cap $u$. These conditions are constant on balls of depth $t_n$, since all the polynomials are integral and $u<t_{n_0}$. Truncation of a word in (2) gives qualifying prefixes at each grid level, by the uniform tail bound. Every qualifying child similarly projects to a qualifying parent.

Fix a qualifying parent and a retained ball at level $n$. For any extension $Q$ to length $N$, its $Q'$ is divisible by $2^{t_n}$ on that ball. Also $2t_n\ge t_N$ for large $D$. Taylor expansion shows that $Q\bmod2^{t_N}$ is constant on the entire ball. Fix a representative $y_0$. Consider the consecutive pairs of suffix digits at even indices $i$ with $n\le i$ and $i+2\le t_N-b$. All source grid lengths $n_0,\ldots,n_{15}$ are even. Each such pair has $V_{i+2}\le t_N$ at $y_0$, so its choices for the necessary value test $Q(y_0)\equiv0\bmod2^{t_N}$ obey the count in Section 1. The unconstrained final segment has at most $A+b+2$ digits because $N-t_N=A$. For large $D$ the covered run is nonempty since $N-n\ge n_0/2>A+b+2$. Consequently the number of candidate extensions is at most
$$
2^{\gamma(N-n)+2(A+b+4)}.
$$
If a representative is a negative integer beyond $-D$, the products used here still have finite valuations; the other negative integers affecting these products were discarded.

For each candidate extension, $v(kQ^{[k]}(y_0))\le u$ since the extension preserves this parent condition. For $y=y_0+2^{t_n}z$ we have
$$
Q^{[k-1]}(y)\equiv Q^{[k-1]}(y_0)+2^{t_n}z\, kQ^{[k]}(y_0)\pmod{2^{t_N}}.
$$
Thus the relative Haar mass passing the necessary $(k-1)$st derivative condition is at most $2^{-(N-n)+u}$. Combining these bounds gives conditional expected qualifying child count at most $2^{-(N-n)/64+2(A+b+4)+u}$ per qualifying parent.

There are at most $3^{n_0}\le2^{2n_0}$ initial candidates. The retained parameter set is measurable before the first step since $t_{n_0}>b$. Integration over the nested balls and multiplication of the sixteen conditional bounds give expected final count at most
$$
2^{\,2n_0-(n_{16}-n_0)/64+16(2A+2b+8+u)}.
$$
The limsup of this exponent divided by $D$ is at most $2r-(1-r)/64+48/2^{20}<-1/100$, where $r=(2/3)^{16}$. Existence has probability at most the expected count. The discarded set costs $O(2^{-D/2^{21}})$. This proves (2).

It remains to remove the derivative cap in (2). For any signed word $F$,
$$F(-4)=1-3d_1+6d_2-6d_3.$$
This is one modulo three, has real absolute value at most 16, and consequently has valuation at most four. Let $D_1=H$, $D_2=\lfloor D_1/2^{20}\rfloor$ and $D_3=\lfloor D_2/2^{20}\rfloor$. If $v(2F^{[2]})\le D_2$, use (2) at $k=2,D=D_1,u=D_2$. Otherwise $v(F^{[2]})\ge D_2$. If $v(3F^{[3]})\le D_3$, use $k=3,D=D_2,u=D_3$. Otherwise all derivatives of orders $0,1,2,3$ have valuations at least $D_3$. Evaluate the Taylor series at $-4$ from the even parameter $y$. For large $H$ all the terms through order three and all terms of order at least five are divisible by 32. The remaining fourth-order term must have valuation at most four. Thus $v(F^{[4]}(y))=0$ and $v(4F^{[4]}(y))=2$. Apply (2) with $k=4,D=D_3,u=2$. For sufficiently large $H$ all these applications meet their hypotheses and the three bounds prove (1).

## 3. Typical windows represent almost all binary digits of information

Let $P=2w$ and $K=3P$. For a fixed even $x$, choose two independent fair binary subsets of the indices $0,\ldots,P-1$. Write $p_P(x)$ for the probability that their sums of the coefficients $\pi_i(x)$ agree modulo $2^{\min(K,V_P(x))}$. By Cauchy–Schwarz, the number of distinct represented residues is at least $1/p_P(x)$.

Fix $0<\eta<1/10$ and put $h=\lfloor\eta P\rfloor$. Discard parameters where some $v(x+i)>P$ for $1\le i\le P$. Outside these balls $V_P\le 2P$, so the modulus exponent is $V_P$. Also discard parameters where, for some $0\le j<P$, the translate $x+j$ lies in the exceptional set in (1) with threshold $h$. These two discards together have normalized even-coset probability $O(P2^{-c' h})$ by translation invariance of Haar measure and a union bound. Call the rest the good parameters. The restriction to the even coset can multiply the full Haar upper bounds by at most two.

Two subsets have the same first $j$ bits and disagree at index $j$ with probability $2^{-j-1}$. Conditional on these bits, divide their difference by $\pm\pi_j(x)$ to get a signed polynomial of the form $F(x+j)$ with constant coefficient one and degree less than $P-j$. The distribution on these polynomials depends only on the bits. If a collision occurs for a good parameter, then
$$
v(F(x+j))\ge V_P(x)-V_j(x)\ge v((P-j)!)\ge P-j-1-\log_2(P+1).
$$
The middle inequality follows because in any string of $P-j$ consecutive integers there are at least $\lfloor(P-j)/2^a\rfloor$ multiples of $2^a$, also for 2-adic starting parameters.

For $j\le (1-4\eta)P$, let $k_j=\lfloor P-j-1-\log_2(P+1)\rfloor$. Then $k_j>2h$ for large $P$. For good parameters at which this collision occurs, (1) and the exclusions force $v(F'(x+j))<h$. For each fixed such polynomial, strong Hensel lifting confines the parameter $x+j$ to the union of at most $P$ balls of depth $k_j-h$ about roots of $F$. The polynomial is nonzero by its value at $-4$. Hence the full Haar measure of these parameters is at most $P2^{h-k_j}$. Average this bound over the later bits, multiply by $2^{-j-1}$, and sum over $j$. For later first disagreements, or identical subsets, the probability is at most $2^{-\lfloor(1-4\eta)P\rfloor}$ in total. Thus with $\mu_{\rm even}$ the normalized uniform law on the even coset,
$$
\int_{\rm good}p_P(x)\,d\mu_{\rm even}(x)\le 2^{-(1-4\eta)P+O(\log P)}.
$$
Markov's inequality now shows that except on a set of measure tending to zero, including the discarded parameters,
$$\log_2(1/p_P(x))\ge(1-5\eta)P.$$
This argument takes a logarithm after removing an exceptional set: an exponentially small exceptional set can dominate the unrestricted mean of the normalized collision probability.

Finally $\min(K,V_P(x))$ is exactly Durfee's $G_K(x\bmod2^K)$, since one may truncate each valuation individually at $K$ before truncating their sum at $K$. The number of distinct residues is his $N_{w,K}(x\bmod2^K)$ and the mean of $\log_2 N_{w,K}/P$ under $\mu_{\rm even}$ is $D_2(w,K)$. The previous estimate gives $\liminf_{w\to\infty}D_2(w,6w)\ge1-5\eta$. Conversely $N_{w,K}\le2^P$ for every $K$ since there are $2^P$ subsets. Letting $\eta$ go to zero proves the window assertion.

Durfee's Theorem 11.17 now gives $\dim_H K_2\ge1$ near a simple zero of a finite word other than $-2$. For an explicit example take $1+\pi_1+\pi_2+\pi_6=(X+2)Q(X)$ with $Q=X+2+(X+1)(X+3)(X+4)(X+5)(X+6)$. We have $Q(0)=362$ and $Q'(0)$ is odd since the product contains two even factors at zero. Hensel gives a simple even zero of $Q$. Since $Q(-2)=-24$, it is different from $-2$ and is a simple zero of the original word as well. The upper bound $1$ is the dimension of $\mathbb Z_2$.

**Quantitative form.** In the previous argument one may instead take $h=\lceil A_0\log_2(P+2)\rceil$ with a fixed absolute $A_0>\max(10,5/c)$, where $c$ is the constant in (1). The discarded parameters have mass $O(P^{-3})$. Cut the first-disagreement sum at $j=P-4h$. Then $k_j>2h$ on the early range, and the integral of the collision probability on the good set is $O(P^{C_0}2^{-P})$ for an absolute constant $C_0$. Indeed the early range costs at most $O(P^3 2^{h-P})$ and the late range at most $2^{4h-P}$. By Markov, except on measure $O(P^{-2})$ including the discarded parameters, $p_P(x)\le P^{C_0+2}2^{-P}$ after increasing $C_0$ by a constant. Thus $P-\log_2N_{w,3P}=O(\log(P+2))$ on that set's complement, and the deficit everywhere is at most $P$. Integration proves the claimed window rate.

**Consequence for the starting-index density.** With $\delta_G$ as in Durfee's Corollary 11.20, the full Hausdorff dimension implies $\delta_G\ge 2^{-o(G)}$. At every positive $\varepsilon$ the lower box dimension of the compact set $K_2$ gives at least $2^{(1-\varepsilon)G}$ depth-$G$ classes meeting $K_2$ for all sufficiently large $G$. Any such class has a finite witness at precision $G$ by truncating an infinite word and reducing its coefficients modulo $2^G$. This consequence improves the previous exponential exponent $0.147$ in that corollary. It leaves a polynomial lower bound open.

**Precision transfer to actual roots.** Let $R_G$ be the Haar measure of $K_2+2^G\mathbb Z_2$. Then, for $G\ge h$ and sufficiently large $h$,
$$ R_G\le\delta_G,\qquad \delta_{G+h}\le R_G+C2^{-ch}, $$
with the constants from (1). The first inequality was just proved. For the second, outside $E_h$, a binary witness $F$ with $v(F(x))\ge G+h$ has $v(F'(x))<h$. Strong Hensel lifting gives an actual root of this word congruent to $x$ modulo $2^G$. In particular, for each fixed $A>0$, a lower bound $\delta_G\gg G^{-A}$ for all sufficiently large $G$ holds if and only if $R_G\gg G^{-A}$ does. For the forward implication take $h=\lceil(A+2)\log_2(G+2)/c\rceil$, so the error is $o(G^{-A})$ and $G+h\sim G$. The result compares surviving residue classes with the depth of a true root; it does not itself establish a polynomial lower bound for either quantity.

## 4. The full dimension of the deterministic factorial subsum law

For each fixed $N\ge1$, let $\nu$ be the law of $\sum_{n\ge N} e_n n!$ with fair independent bits. Define $C_k=2^k\Pr(v(X-X')\ge k)$ for independent copies $X,X'$ of this sum. Then
$$\log_2 C_k=O_N\!\left(\frac{k\log\log(k+4)}{\log(k+2)}\right).$$
In particular the actual law has correlation dimension one. Every Borel set of positive $\nu$-measure has Hausdorff dimension one, including the full support $E_N$. The [separate nullity proof](dyadic-factorial-subsums.md) shows $\mu(E_N)=0$. The upper bound above still leaves room between subexponential and the polynomial rate predicted in Durfee's Conjecture 11.44.

To prove it, choose an even $a\ge N$ fixed, and partition the coefficients from $a!$ onward into groups of $P=2w$ consecutive factorials with $w$ odd. A block starting at $n$ has relative coefficients $(n+s)!/n!=\pi_s(n)$ for $0\le s<P$. To have a collision at depth $v((n+P)!)$, the prefix through $(n-1)!$ must have its difference divisible by $2^{v(n!)}$. Given that difference and the previous digits, the next block must then hit a prescribed residue with its normalized difference law, up to the invertible factor $n!/2^{v(n!)}$. The condition implies the analogous congruence at the truncated relative depth $G=\min(3P,v((n+P)!/n!))$. At this depth the block difference law has maximum atom at zero, by Cauchy–Schwarz applied to two translates of its one-copy law. Its maximum is exactly $p_P(n)$. Thus, regardless of the initial digits before $a!$, the probability of collision through any final block boundary is at most the product of these $p_P(n)$ over the blocks.

The quantity $p_P(n)$ depends only on $n\bmod2^{3P}$. As $n$ runs through $a,a+P,\ldots$, its residues run through every even class exactly once each period of $2^{3P-1}$ blocks, since $w$ is odd. The quantitative bound in Section 3 gave the same typical estimate for $-\log_2 p_P$ itself. Its mean per block is at least $P-O(\log(P+2))$. Take $b$ to be the largest grid boundary at most $k$, so $v(b!)\le k$ and collision modulo $2^k$ implies collision at that boundary. The blocks from $a$ to $b$ cover $k-O_N(P)$ indices. Discarding the last incomplete type period loses at most $P2^{3P}$ units in the lower estimate for the sum of the block exponents. Consequently
$$
\log_2 C_k\le O_N(P)+O(k\log(P+2)/P)+P2^{3P}.
$$
Take $P=2w$ within four below $(\log_2 k)/6$, with $w$ odd. This gives the upper bound. A fixed initial normalization by $2^{v(N!)}$ only shifts $k$ by a fixed amount. Finally $C_k\ge1$ by Cauchy–Schwarz. Thus the collision probability is $2^{-k+o(k)}$. For every $s<1$ the series $\sum_{k\ge0}2^{sk}\Pr(v(X-X')\ge k)$ converges, giving finite $s$-energy. Restriction to a set of positive $\nu$-mass and the energy form of the mass distribution principle imply the dimension assertion.

### Exact dimensions at every fixed parameter

For $x\in\mathbb Z_2$ let $E(x)$ be the set of all $\sum_{i\ge0} e_i\pi_i(x)$, and let $\nu_x$ be the law under independent fair bits. At a negative integer $-r$ with $r\ge1$ the products vanish from index $r$ onward, so $E(-r)$ is finite. At every other parameter the exact formula is
$$
\dim_H E(x)=\underline{\dim}_{\rm cor}\nu_x
=\frac{1}{1+\limsup_{n\to\infty} v(x+n)/n}.
$$
Here $1/(1+\infty)=0$. Every Borel subset of $E(x)$ with positive $\nu_x$-mass has this same Hausdorff dimension.

In fact put $V_n=v(\pi_n(x))$, $t=t_x(k)=\min\{n:V_n\ge k\}$, and $q_k=\Pr(v(X-X')\ge k)$ for independent copies with law $\nu_x$. Uniformly in $x$ as $t\to\infty$,
$$
t-O\!\left(t\,\frac{\log\log(t+4)}{\log(t+2)}\right)
\ \le\ -\log_2 q_k \ \le\ t .
$$
For the upper bound on $-\log_2q_k$, equality of the first $t$ bits suffices. For the lower bound, take the initial index $a\in\{0,1\}$ for which $x+a$ is even. Use the complete length-$P$ blocks ending at a grid boundary at most $t-1$, where the total valuation is strictly less than $k$. The preceding block argument applies since $\pi_{n+s}(x)=\pi_n(x)\pi_s(x+n)$. The clock $x+a+jP$ runs through all even classes modulo $2^{3P}$ in each complete period, also for nonintegral $x$. The lower bound for $-\log_2 q_k$ is therefore $t-O(P+t\log(P+2)/P+P2^{3P})$. Choose $P$ within four below $(\log_2 t)/6$ as above.

Put $d=\liminf_{n\to\infty} n/V_n$. At depth $k$ the Hausdorff dimension upper bound follows from the cover at $k=V_n$ by at most $2^n$ cylinders. For the lower bound note that $k\le V_{t_x(k)}$ and $t_x(k)\to\infty$. Conversely at $k=V_n$ we have $t_x(k)\le n$. Hence $\liminf_{k\to\infty}t_x(k)/k=d$. The collision estimate implies finite $s$-energy for every $0<s<d$, which proves the matching lower bound on every set of positive mass and identifies the lower correlation dimension. The case $d=0$ follows from the upper bounds and nonnegativity.

To evaluate $d$, put $M_n=\max_{1\le i\le n}v(x+i)$ and $b=\lfloor\log_2n\rfloor$. For $1\le r\le b$, the count of multiples of $2^r$ in the $n$ factors differs from $n/2^r$ by at most one. For $r>b$ there is at most one multiple, and it occurs for exactly $(M_n-b)_+$ such levels. Thus $V_n=n+M_n+O(\log(n+2))$. Moreover $\limsup M_n/n=\limsup v(x+n)/n$, by splitting the maximum at any fixed initial index and then letting that index grow. This proves the formula.

The parameters giving $\dim_H E(x)<1$ form a set of Hausdorff dimension zero. Indeed their nonintegral part is contained in the union over positive integers $j$ of the limsup of the balls $x\equiv -n\bmod 2^{\lceil n/j\rceil}$. For any $s>0$ the sum of the $s$-powers of the diameters converges. Every dimension in $[0,1]$ does occur. To realize $1/(1+\alpha)$ for $0<\alpha<\infty$, start with a sufficiently large positive integer $n_1$, take $h_i=\lfloor\alpha n_i\rfloor$, and set $n_{i+1}=n_i+2^{h_i}$. The exponents increase strictly. The parameter $x=-\lim_i n_i$ has $v(x+n_i)=h_i$, while for $n_i<n<n_{i+1}$ it has $v(x+n)=v(n-n_i)<h_i$. Taking $h_i=n_i^2$ realizes dimension zero at a nonintegral parameter. The choice $x=0$ realizes dimension one.

Every $E(x)$ has Haar measure zero. For a parameter with infinitely many one bits, set $a=x\bmod 2^r$ in $[0,2^r)$ and $n=2^r-a$. The factors of $\pi_n(x)$ have the same valuations as the factors of $(2^r)!/a!$ until the last factor, whose valuation can only increase. Thus $V_n\ge b=n-1+s_2(a)$ by Legendre’s formula. Only the first $n$ bits can affect a sum modulo $2^b$. Also $b\le2^r$ since $s_2(a)\le a$. It follows for every $k\ge 2^r$ that
$$
\mu(E(x)+2^k\mathbb Z_2)\le 2^{n-b}=2^{1-s_2(a)}.
$$
The right side tends to zero, and it gives an upper bound $k^{-1/2+o(1)}$ for Haar-almost every parameter by the strong law for its binary digits with $r=\lfloor\log_2 k\rfloor$. Negative integers have finite support. A parameter with finitely many one bits is a nonnegative integer $N$; its set is the factorial subsum set starting at $N!$ divided by $N!$. For $N=0$ the coefficient $0!=1$ contributes an additional two-point translate. Nullity in these cases follows from the [fixed factorial tail theorem](dyadic-factorial-subsums.md).

**Verification.** The following independent finite controls check every fibre of 192 small signed windows, 14,112 first-disagreement factorizations, all 27 signed anchors, the two strict constant inequalities, and the simple-root seed modulo $2^{12}$. They do not substitute for the asymptotic proof. [Finite checker](check_dimension_one.py)

## 5. A finite lower bound on the density of starting indices

The window estimate also gives
$$
\delta_G \ \ge\ 2^{-O(G\log\log(G+4)/\log(G+2))}.
$$
Here is a finite form of Durfee's construction that controls the depth reached by the individual roots. Choose $P=2w$ with $w$ odd within four below $(\log_2G)/6$, set $K=3P$, and use the simple zero $\alpha$ of the seed $F_0=1+\pi_1+\pi_2+\pi_6$ from Section 3. Let $\lambda=v(F_0'(\alpha))<\infty$. Put $a_0=4K+20$, $a_i=a_0+iP$, and $M=\lceil(\log_2(G+2))^4\rceil$. Stop the blocks at the largest grid boundary $a_L\le G-M$. All assertions below concern sufficiently large $G$.

For each block starting at $a_i$, take one binary subset representative for every distinct sum of its relative coefficients at type $\tau_i=(\alpha+a_i)\bmod2^K$, modulo $2^{G_K(\tau_i)}$. Choose one such representative independently and uniformly from each block. Add those bits to the seed, producing a finite word $F$. Its valuation at $\alpha$ is at least $v(\pi_{a_0}(\alpha))\ge v(a_0!)$. Its derivative there retains valuation $\lambda$ by the first-derivative tail bound in Section 2. Hensel gives a root $z$ congruent to $\alpha$ modulo $2^{v(a_0!)-\lambda}$; it is the unique root in $\alpha+2^{\lambda+1}\mathbb Z_2$, because Taylor differences there have exact valuation $v(x-y)+\lambda$. This ball estimate holds for every perturbed word and its root. In particular $z\equiv\alpha\bmod2^K$ and $v(z+2)=v(\alpha+2)<\infty$.

All factors $z+s$ used below are nonzero: $z$ is even, $v(z+2)<\infty$, and $F(-s)\equiv1\bmod(s-1)$ for $s\ge3$. Two codes differing first in block $i$ have distinct roots $z,z'$, and
$$v(z-z')< V_{a_{i+1}}(z)-\lambda,\qquad V_n(z)=v(\pi_n(z)). \tag{3}$$
Indeed evaluate their polynomial difference at $z$. The first differing normalized block has valuation less than $G_K(\tau_i)$ because $z\equiv\alpha\bmod2^K$. The following blocks have valuation at least $V_{a_{i+1}}(z)$, and $G_K(\tau_i)\le V_{a_{i+1}}(z)-V_{a_i}(z)$. Therefore the differing block determines the valuation. Applying the Taylor difference identity to the second word at $z,z'$ proves (3).

For each integer $s\ge3$, $F(-s)$ is an ordinary integer congruent to one modulo $s-1$. Its real absolute value is bounded by $4s!$ by summing the descending factorial products through index $s-1$; later terms vanish. It follows that $v(z+s)\le\log_2(4s!)$. Indeed $v(F(z)-F(-s))\ge v(z+s)$ by integrality and $F(z)=0$. This proves in particular that $z$ is not a negative integer. The first two factors are controlled by parity and $v(z+2)=v(\alpha+2)$. Counting multiples at each valuation level, as before, gives uniformly in the code
$$
V_n(z)\le n+\max_{s\le n}v(z+s)\ll n\log(n+2).
$$

Let $J=\lceil3\log_2 G\rceil$. Then $a_J=O((\log G)^2)$, so $V_{a_J}(z)<M$ for all codes and all sufficiently large $G$. By (3), codes with different first $J$ choices have roots in different classes modulo $2^M$. Each block has at least two choices (the empty set and the first relative coefficient one). Thus the probability of a root in any prescribed depth-$M$ class is at most $2^{-J}$. Except on probability at most $a_L2^{-J}$, no factor $z+s$ with $1\le s\le a_L$ has valuation at least $M$. For these codes $V_{a_L}(z)\le a_L+M\le G$. By (3) the roots of distinct such codes lie in distinct depth-$G$ classes. Each class belongs to the event defining $\delta_G$, witnessed by its finite word.

All codes have equal probability. Thus at least $(1-a_L2^{-J})\prod_{i<L}N_{w,K}(\tau_i)$ depth-$G$ classes qualify. The types $\tau_i$ cycle through the even residues once per $2^{K-1}$ blocks. The mean $\log_2N_{w,K}$ is at least $P-O(\log P)$ by Section 3. Discarding a final incomplete type period gives
$$
\sum_{i<L}\log_2N_{w,K}(\tau_i)\ge
G-O\big(M+a_0+P+(G/P)\log P +P2^{3P}\big).
$$
Divide the class count by $2^G$ and use $P\asymp\log G$ and $2^{3P}\le\sqrt G$ to obtain the claimed lower bound.

## 6. Direct dimension proof from the same code

The following argument also proves the dimension step without taking the window-code dimension theorem as an assumption. Fix any sufficiently large $P=2w$ with $w$ odd, $K=3P$ and the seed, index grid, and code families of Section 5. Take independent uniform choices in *all* the blocks. The roots obtained by truncating this code form a Cauchy sequence: if two finite words agree through the blocks ending at $a_s$, their polynomials differ everywhere by a multiple of $\pi_{a_s}$, of valuation at least $v(a_s!)\to\infty$. Evaluating at a root and applying the same Taylor difference identity on the seed ball shows that the root difference has valuation at least $v(a_s!)-\lambda$. Their limit $z$ is a zero of the infinite word, by uniform convergence of the polynomial tails. It belongs to $K_2$. This defines a continuous map from the compact product of code choices. Give its image the pushforward probability measure $\nu$.

The separation inequality (3) still holds for infinite codes: all terms after the first differing block have valuations at least $V_{a_{i+1}}(z)$ and the same Taylor identity follows by convergence. The negative-anchor bound $V_n(z)\ll n\log(n+2)$ is also uniform in these codes since the word still terminates at every argument $-s$, $s\ge3$. Thus the map is injective. For fixed $\varepsilon>0$ and large integers $k$, the uniform upper bound gives $V_{a_{\lfloor\sqrt k\rfloor}}(z)<\varepsilon k$ for all codes. Any residue ball of depth $\lceil\varepsilon k\rceil$ contains roots from at most one choice of the first $\lfloor\sqrt k\rfloor$ blocks, by (3). Its $\nu$-mass is at most $2^{-\lfloor\sqrt k\rfloor}$. There are only $P$ integers $i$ in the interval $(a_k,a_{k+1}]$. The probability that any $v(z+i)\ge\lceil\varepsilon k\rceil$ in this interval is therefore at most $P2^{-\lfloor\sqrt k\rfloor}$. This is summable. By Borel–Cantelli and then by taking $\varepsilon\downarrow0$ through a countable sequence, $\max_{i\le a_k}v(z+i)=o(k)$ for $\nu$-almost every $z$. The finitely many early factors have finite valuations as above. Since $v(a_k!)\le V_{a_k}(z)\le a_k+\max_{i\le a_k}v(z+i)$, we obtain $V_{a_k}(z)/k\to P$.

Given a large integer radius exponent $R$ at such a $z$, choose the largest $k$ with $V_{a_k}(z)-\lambda\le R$. By (3), every further code whose root is congruent to $z\bmod2^R$ agrees in the first $k$ blocks. Consequently
$$
-\log_2\nu(z+2^R\mathbb Z_2)\ge\sum_{i<k}\log_2N_{w,K}(\tau_i).
$$
Here $R<V_{a_{k+1}}(z)-\lambda$ and $V_{a_{k+1}}(z)/k\to P$. The complete periodic sequence of types gives $\lim_{k\to\infty} k^{-1}\sum_{i<k}\log_2N_{w,K}(\tau_i)=P D_2(w,K)$. Thus the lower local dimension of $\nu$ is at least $D_2(w,K)$ almost surely. The mass distribution principle gives $\dim_HK_2\ge D_2(w,K)$. Taking the widths from Section 3 proves dimension one.

**Derivative control within the cancellation set.** There is a subset of $K_2$ of Hausdorff dimension one such that each $x$ in it has a constant $C_x$ with
$$
\sup_F \min\{v(F(x+j)),v(F'(x+j))\}\le C_x\log_2(j+2)
\qquad(j=0,1,\ldots),
$$
where $F$ ranges over every signed word with constant digit one. Infinite words are included by uniform convergence of the values and derivatives. In particular every such word that vanishes at one of these parameters $x$ has a simple zero there.

Indeed, the exceptional event $E_h$ in (1) is a union of depth-$h$ classes because each polynomial value and derivative are constant modulo $2^h$ on each class. It uses at most $C2^{(1-c)h}$ such classes. Choose an $s$ with $1-c/2<s<1$. By the dimension theorem and Frostman's lemma there is a probability measure $\sigma_s$ carried by $K_2$ with $\sigma_s(B)\le C_s2^{-sh}$ on all depth-$h$ balls. The same cover after any translation therefore gives $\sigma_s(E_h-j)\le C C_s2^{-ch/2}$. For $r\ge1$, take $h_r=\lceil 8r/c\rceil$ and sum over $0\le j\le2^r$: the failure probabilities are summable in $r$. Borel–Cantelli shows that almost every $x$ avoids all these events for all large $r$. For an individual $j$, use the first such $r$ above $\log_2(j+1)$, absorbing the finite initial bound into $C_x$. The good set has dimension at least $s$ for every $s$ in this interval and hence dimension one.
