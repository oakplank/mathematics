# A power bound of 5/32 for starting indices in Erdős problem 404

Jacob Branch (@oakplank) with Codex. Research preprint, 29 November 2026.

**Theorem.** Let $\delta_G$ be the natural density of positive starting indices $a$ for which a finite sum of distinct factorials starting at $a!$ can gain at least $G$ factors of two beyond those in $a!$. There is an absolute constant $C$ such that
$$\delta_G\le C G^{-5/32}\qquad(G\ge1).$$

Durfee's alternate October draft gives the explicit global bound $2^{1/80}G^{-1/80}$ for $G\ge2^{3072}$ and asks for a larger exponent. The exponent here is 12.5 times as large. The proof uses no numerical certificate and gives an asymptotic estimate with an unspecified constant. The stronger prior exponent $0.227$ outside the class $14\bmod16$ still applies there. Whether even one positive starting index can gain arbitrarily many factors of two remains open. [Prior global bound](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/note.md#L1973-L1982) · [Request to improve the exponent](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/note.md#L2153) · [Main-branch estimate](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/note.md) · [Erdős problem 404](https://www.erdosproblems.com/forum/thread/404?order=oldest)

## Count roots of the prefix polynomials

An original word is $F=1+\sum_{i\ge1}e_i\pi_i$ with $\pi_i(X)=\prod_{j=1}^i(X+j)$ and finitely many nonzero bits. At a positive integer $a$, $F(a)$ is the chosen factorial sum divided by $a!$. The depth-$G$ event is a union of classes modulo $2^G$, since $v_2(\pi_i(x))\ge v_2(i!)$ uniformly in $x$. Its natural density equals its Haar probability on $\mathbb Z_2$. For $G\ge1$ a witness requires even $x$ and $e_1=1$ by parity. Therefore $F=(X+2)P$.

We use the reduced factorial polynomials $b_i(X)=(X+1)\prod_{j=3}^{i}(X+j)$ for $i\ge2$. Let $P_m=1+\sum_{i=2}^{m-1}e_i b_i$ for independent fair binary digits $e_i$. The original word with its first digit set to one is $(X+2)P_m$. Write $v=v_2$ and $M_h(x)=\max_{1\le i\le h}v(x+i)$. Put $B_h=\lceil12\log_2(h+2)\rceil$ and $T_h=h-3B_h-4$. The estimates below apply to sufficiently large $h$.

**Mean root bound.** Uniformly in $m\ge h$, the expected number of even roots $r\in\mathbb Z_2$ of $P_m$ for which $v(P_m'(r))\ge h$ and $M_h(r)\le T_h$ is at most $h^{O(1)}2^{-h/2}$.

This uses the following count on the even parameter space. Write $U_n(x)=v(b_n(x))$ for $n\ge2$ and $t_n=n-B_h$. Let $Z_h(x)$ count the $2^{h-2}$ distinct bit strings of length $h-2$ whose polynomial $P_h$ has
$$
v(P_h(x))\ge U_h(x),\qquad v(P_h'(x))\ge t_h,\qquad v(P_h''(x))=1.
$$
Then
$$
\int_{\{x\ {\rm even},\, M_h(x)\le T_h\}}Z_h(x)\,d\mu(x)
\le h^{O(1)}2^{-h/2}. \tag{1}
$$
Here and below $\mu$ is Haar probability on $\mathbb Z_2$. We include the counting argument to make explicit that (1) bounds the expected **number** before passing to the probability of any witness.

On a stratum $M_h(x)=s\le T_h$, start at $n_0=s+3B_h+4$ and repeatedly take $N=\min(h,2n-s-2B_h-3)$. This ends at $h$ in $O(\log h)$ windows: before the final cap, $n-s-2B_h-3$ doubles. For $n\le j$ and $0\le l\le2$, the $l$-th Hasse derivatives of $b_j$ have valuation at least $t_n$ whenever $j\ge n$ and $n_0\le n\le h$. Indeed the factors from $x+3$ through $x+j$ are consecutive; removing at most $l$ of them leaves valuation at least $v((j-2)!)-l\lfloor\log_2(j-2)\rfloor$. Legendre's formula gives $j-O(\log j)$ with an absolute constant at most 4 in front of $\log_2(j+2)$. For $j\le h$ this gives $n-B_h$ directly; for $j>h$ use monotonicity of $j-4\log_2(j+2)$ for $j\ge10$.

Count prefixes at level $n$ satisfying the three inequalities defining $Z_h$ with indices $n,t_n$. On a parameter ball of depth $d_n=t_n-1>s$, all factor valuations up to $h$ are fixed, and $U_N\le N+s\le 2d_n$. Indeed no factor has valuation greater than $s$, and counting multiples of $2^k$ gives $v(\pi_N)\le N+s$. A polynomial's second derivative is even; hence the derivative-valuation test $v(P_n')\ge t_n$ is constant on that ball. Once the test holds, $P_n$ is constant modulo $2^{2d_n}$ there by Taylor expansion. The second derivative test is constant there as well. The stratum is a union of these balls and of every finer ball used.

If the parent passes, every bit extension to length $N$ retains its derivative divisible by $2^{t_n}$ and its second derivative of valuation one. Its value is therefore constant modulo $2^{U_N}$ throughout the parent ball. At least $(N-n)/2-1$ of the values $U_i$, $n\le i<N$, are distinct and below $U_N$, since the valuations strictly increase at each even factor and every pair contains one. Choosing one index at each distinct valuation gives sums distinct modulo $2^{U_N}$. At most $2^{(N-n)/2+1}$ extensions can meet the value test. For each such extension $Q$, the Taylor formula gives $v(Q'(x)-Q'(y))=1+v(x-y)$ on the parent ball for distinct $x,y$, since $v(Q'')=1$ and $d_n>1$. The relative volume meeting $v(Q')\ge t_N$ is thus at most $2^{-(N-n)}$. Every qualifying child projects to a qualifying parent by truncation, including the value test by $b_i/b_n\in\mathbb Z_2[X]$ for $i\ge n$. These bounds give a conditional count factor at most $2^{1-(N-n)/2}$.

At the initial level the same distinct valuation argument on the indices $2,\ldots,n_0-1$ gives at most $2^{n_0/2+1}$ qualifying prefixes, at every point. Thus the integrated count on the stratum is at most $\mu(M_h=s)\,h^{O(1)}2^{n_0-h/2}$. A union bound gives $\mu(M_h=s)\le h2^{-s}$; with $n_0=s+O(\log h)$, summation over $s$ proves (1).

To deduce the mean root bound, suppose $P_m$ has an even root $r$ in the stated stratum with $v(P_m'(r))\ge h$. Throughout its ball $r+2^h\mathbb Z_2$ we have $v(P_m)\ge2h$ and $v(P_m')\ge h$, by Taylor expansion. Also $M_h$ agrees with its value at $r$ throughout that ball, since $M_h(r)<h$. For any even $y$ with these simultaneous bounds, evaluation at $-4$ forces $v(P_m''(y))=1$. In fact $P_m(-4)=1-3e_2+3e_3$ has valuation at most two. In its Taylor expansion at $y$, the constant, linear, and all degree at least three terms are divisible by eight. The remaining term forces $v(P_m^{[2]}(y))=0$. On this ball $U_h\le h+M_h\le2h$, so the first $h-2$ digits of $P_m$ give a prefix counted by $Z_h$. The probability of this for a random $P_m$ at a fixed $y$ is exactly $Z_h(y)/2^{h-2}$.

Each $P_m$ has at most two even roots counted with multiplicity. On writing $X=-4+2z$ the constant coefficient has valuation at most two and all terms of degree $i\ge3$ have valuation at least $i$. Thus the Strassmann bound gives at most two zeros in $z\in\mathbb Z_2$. The union of the radius $2^{-h}$ balls just constructed has mass at least half their total mass counting overlaps. Integrating first in the parameter and then in the random digits, (1) bounds the mean root count by
$$2^{h+1}\cdot 2^{-(h-2)}\cdot h^{O(1)}2^{-h/2}.$$
This proves the assertion. In particular there is no factor depending on the full word length.

## Count Hensel roots at the stopping index

Set $K=\lfloor\log_2G\rfloor$, $H=\lfloor K/3\rfloor$ and $m=4K+20$. We take $K$ sufficiently large. Write $a=x\bmod2^K$ in $[0,2^K)$, $n=2^K-a$, $j=v(x+2)$ and $z(a)=s_2(a)-j$, where $s_2$ counts binary ones. Discard the classes $n<m$, of measure $O(m2^{-K})$. This includes $a=2^K-2$. In every remaining class $j=v(a+2)<K$ is fixed.

Put $t'=n-1+z(a)$. All reduced terms of index at least $n$ vanish modulo $2^{t'}$. Indeed, the original product $\pi_n$ at $a$ has valuation $v((2^K)!)-v(a!)=n-1+s_2(a)$. At $x$ its first $n-1$ factors have those same valuations, its last has valuation at least $K$, and division by $x+2$ costs $j$. Also $t'\le G-j$, since $s_2(a)\le a$. Every witness satisfies $v(P(x))\ge G-j$ and $v(P_n(x))\ge t'$.

First remove the event that some witness has $v(P'(x))>H$, including $P'(x)=0$. Its probability is $H^{O(1)}2^{-H/2}$. To see this, discard $M_H>H/2$ by the union bound. On $M_H\le H/2$ the witness gives a prefix in $Z_H$: we have $U_H\le H+M_H\le G-j$, its tail vanishes to the required orders, and evaluation at $-4$ forces $v(P'')=1$. Apply (1), since $H/2\le T_H$ for large $H$.

For a remaining witness of exact slope $d=v(P'(x))\le H$, its prefix $P_m$ has $v(P_m(x))\ge K+H$ and $v(P_m'(x))=d$. This follows from the uniform derivative bounds above since $m=4K+20$. Strong Hensel lifting gives a root $r\equiv x\bmod2^K$ of $P_m$, of the same slope $d$: if $P_m(x)\ne0$, then $v(r-x)=v(P_m(x))-d\ge K>d$. Each root determines a single class modulo $2^K$.

Let $W_a(d)$ count the prefixes eligible in a chosen set of classes at this slope. The sum over $a$ is at most $2^{m-2}$ times the mean number of eligible roots of a random length-$m$ prefix. Each prefix has $2^{n-m}$ extensions through index $n-1$. On any class containing a witness for an extension, $v(P_n')=d$ throughout. For distinct $y,y'$ in it, Taylor expansion gives $v(P_n(y)-P_n(y'))=d+v(y-y')$ since $K>d$. Hence $v(P_n)\ge t'$ occupies at most one class modulo $2^{t'-d}$, of measure at most $2^{d-t'}$. Here $t'-d>K$ because $n\ge m$ and $j<K$. On classes with $z(a)\ge w$, the contribution at this slope is consequently bounded by
$$
2^{m-2}\mathbb E[\#\text{ eligible roots}]\;2^{1-m+d-w}.
$$
The ordinary bound on the mean is two. Restricting to $M_d\le T_d$ gives the stronger bound $d^{O(1)}2^{-d/2}$ proved above, since $r\equiv x\bmod2^K$ preserves that condition.

## A digit estimate on sets determined by the first $d$ bits

Fix $0<\theta<1$, put $q=(1+2^{-\theta})/2$ and $A=-\log_2q$. For even $a=x\bmod2^K$ other than $2^K-2$, use $z(a)=s_2(a)-v(a+2)$ as before. If $1\le d<K$ and $E$ is a union of even classes modulo $2^d$, then for every real $w$,
$$\mu(E\cap\{a\ne2^K-2,\ z(a)<w\})\le 2^{2\theta}\,2^{\theta w}q^{K-d}\mu(E). \tag{2}$$

Write $u=(a+2)\bmod2^K$. For even $a\ne2^K-2$, adding two flips $v(a+2)-1$ ones to zero and one zero to one. Thus $z(a)=s_2(u)-2$. Translation by two sends each residue class modulo $2^d$ to one such class among the $K$-bit residues. There the top $K-d$ bits of $u$ are independent fair bits. The conditional mean of $2^{2\theta}2^{-\theta s_2(u)}$ is at most $2^{2\theta}q^{K-d}$, even before removing the exceptional $u=0$. Markov's inequality gives (2).

**Finish the proof of the theorem.**

Let $b>0$ be a fixed number chosen below. For each exact reduced slope $d=v(P'(x))\le H$ sufficiently large, define two covering sets of even parameters

$$E_d=\{M_d\le T_d,\ Z_d\ge1\},\qquad J_d=\{M_d>T_d\}.$$

A witness of slope $d$ belongs to their union. On $M_d\le T_d$ its length-$d$ prefix meets the three tests defining $Z_d$ by the tail, curvature and divisibility estimates above. Both sets are unions of classes modulo $2^d$. For $E_d$, the proof of (1) shows that the final prefix tests are constant modulo $2^{d-B_d-1}$ on each stratum, whose membership is also fixed at that depth. For $J_d$ it follows from $T_d<d$. Equation (1) bounds $\mu(E_d)$ by $d^{O(1)}2^{-d/2}$. The union bound gives $\mu(J_d)\le d2^{-T_d-1}=d^{O(1)}2^{-d}$.

On $E_d$ use $w=bK+d/2$. By (2), the measure of the low-digit event $z(a)<w$ on $E_d$ is at most a polynomial in $K$ times
$$2^{-d/2}\,2^{\theta(bK+d/2)}q^{K-d}
=2^{-(A-\theta b)K+(A-(1-\theta)/2)d}.$$
For $z(a)\ge w$ the eligible Hensel roots retain the bound on $M_d$ since they are in the witness's class modulo $2^K$. The mean root bound saves $2^{-d/2}$ up to a polynomial factor. The measure there is at most $K^{O(1)}2^{d-w-d/2}=K^{O(1)}2^{-bK}$.

On $J_d$ instead take $w=bK+d$. Its smaller measure in (2) bounds the low-digit part by $K^{O(1)}2^{-(A-\theta b)K+(A-(1-\theta))d}$. For the high-digit part the ordinary bound of two even roots per prefix gives $O(2^{d-w})=O(2^{-bK})$. For the bounded number of small slopes, including zero, use this same high-digit estimate and apply (2) on the whole even class at depth one. Factors depending on these finitely many slopes are absolute constants.

It remains to choose constants. Put $c=5/32$, $\theta=11/21$ and $\eta=A-5/21$. Then $\eta>0$. Indeed $23^{21}<2^{11}16^{21}$ gives $2^{-11/21}<16/23$, and $2^5 39^{21}<46^{21}$ gives $q<39/46<2^{-5/21}$. Take $b=c+\eta/2$. Since $(1+\theta)c=(1-\theta)/2=5/21$, the decay exponent in $K$ on the low-digit part of $E_d$ is
$$A-\theta b+\big((1-\theta)/2-A\big)d/K
=c+\eta(1-d/K-\theta/2).$$
This exceeds $c$ by a fixed positive amount uniformly for $d\le K/3$. The exponent for $J_d$ gains another $(1-\theta)d/(2K)$, so the same bound holds there. Bounded slopes have the same estimate up to a constant. High-digit sets have exponent $b>c$, and the large derivative event has exponent $1/6>c$ up to polynomial factors. The strict margins absorb those factors and the sum over the $O(K)$ slopes. Since $2^K\le G<2^{K+1}$, this proves $\delta_G=O(G^{-5/32})$. Increasing the constant covers the finitely many small $G$.

**Credit and verification.** Durfee introduced the digit-sum stopping index, derivative populations and the distinct-valuation count for this problem. The argument here removes the common factor $X+2$, counts roots of the reduced prefixes on parameter classes adapted to their derivatives, and estimates binary digit counts conditional on the low bits of the parameter. The proof is analytic. The exact checker tests the reduced words, the stopping index, the Hensel prefix counts, the conditional digit law and the lifts on parameter classes. Lean checks the integer anchor and curvature step and the local distance identity on the 2-adic integers. The full density theorem has a written proof. [Exact checker](check_global_density.py) · [Lean lemmas](GlobalDensity.lean) · [Proof of the underlying parameter count](global-density.md)
