# Short intervals and the largest denominators in Erdős problem 295

Companion to [The typical excess in Erdős problem 295](typical-excess.md), 28 November 2026. Equation numbers refer to that manuscript. Write $D(N)=k(N)-(e-1)N$, where $k(N)$ is the minimum number of distinct unit fractions, with denominators at least $N$, that sum to $1$.

## 1. Uniform lower bounds in short intervals

**Theorem 1.** Fix $0<\varepsilon<1$. There is $c_\varepsilon>0$ such that the following holds for all sufficiently large $X$. Let $I$ be any interval of length $Y=g\sqrt X$ contained in $[X,2X]$, with $2\le g\le\sqrt X$. Then
$$
\#\{N\in I\cap\mathbb Z:D(N)\le c_\varepsilon\log g\}
\ll_\varepsilon \sqrt X\,g^\varepsilon .
$$
In particular, if $g$ tends to infinity, the fraction of exceptional starts tends to zero uniformly over the position of $I$. For example, in every interval of length $\sqrt X\log X$ in $[X,2X]$, the proportion of starts with excess below $c\log\log X$ is $O(1/\sqrt{\log X})$. This example takes $\varepsilon=1/2$.

### A local counting lemma

Use $F(d)=d\log(eX/d)$ on $[0,X]$, $F(0)=0$, and $\Phi(u)=F^{-1}(\min(u,X))$ as in the main proof. Let a family of starts lie in an interval of length $Y\le X$. At each start choose one representation and a core $B$. Suppose the log denominator of $s(J_N)-s(B)$ is at most $H$. The remaining tail has at most $Q=O(\log X)$ terms, each of log height at least $1$. Let $\gamma$ be the positive constant in (3). We may decrease it to at most $1$. With the absolute group constant $K$ in (9) chosen sufficiently large, suppose
$$
F(\sqrt X)\le KH,\qquad H\le\gamma X/2,\qquad R=F(Y)>H.
$$
There are absolute constants $C>1$ and $C_0$ for which the family has at most
$$
(1+\Phi(H))C^{Q+1}\binom{L+Q}{Q},
\qquad L=\left\lceil 2+\log_2(R/H)\right\rceil .
\tag{A}
$$
The lower threshold on $X$ may depend on the constant in $Q=O(\log X)$. If $H\ge R$, the family contains at most $1+Y\le1+\Phi(H)$ integer starts.

**Proof.** For each tail denominator $y$ put $z=\log y$. Replace $z$ by $\max(H,\min(z,R))$ and round down to the largest power of two not exceeding this number. Denote the resulting label by $w$. In particular $w\le\max(H,\min(z,R))<2w$. The number of label values is at most $\lfloor\log_2R\rfloor-\lfloor\log_2H\rfloor+1\le L$.

Sort labels in increasing order and keep the group rule $w_i>K S_{i-1}$ from §3, where $S_i=H+2\sum_{j\le i}w_j$. Every term raised to $H$ before rounding has label at most $H$. It precedes every group and lies in the base. Every term capped at $R$ has the largest possible label. It cannot precede a group start, since a repeated or smaller label cannot start a group. Thus before a group the actual heights are less than twice their labels, and within a group all actual heights are at least its starting label. These are exactly the height comparisons used in (9). The restriction $F(\sqrt X)\le KH$ ensures that $F(d)>K S_{i-1}$ implies $d>\sqrt X$. It suffices for the use of the endpoint lower bound. All group starts also satisfy $h>KH\ge F(\sqrt X)$, so $2Qe^{-h}<e^{-h/2}$ uniformly for large $X$.

If any height was capped, then $S_q\ge R$. Otherwise (3) and the core error imply $\sum z\ge\gamma X-H\ge\gamma X/2$, so that $S_q\ge\gamma R/2$. Take $K\ge 2/\gamma$. Then $\Phi(KS_q)\ge Y$, which supplies the root diameter for §4. Equation (9) applies at every subsequent subdivision. Equation (10) and the argument of §4 bound the number of children for a group of $t$ terms by $C_0^t$.

For a base of $m$ terms, $S_m\le H(1+2K)^m$. By (10), its final occupied set contains at most
$$
1+\Phi(KS_m)
\le 1+4K^2(1+2K)^{2m}\Phi(H).
$$
This also holds when no group starts, by the root diameter bound. Multiplying over the groups proves a bound of $(1+\Phi(H))C^{q+1}$ for each profile. There are at most $\binom{L+Q}{Q}$ multisets of up to $Q$ labels. This proves (A). The case of no possible tail terms is empty by (3) and $H\le\gamma X/2$.

### Proof of Theorem 1

Choose a shortest representation with $D(N)\le b\log g$, where $0<b\le1$ will depend on $\varepsilon$. Take the core through $20X$. By (6) there are at most $Q=\lceil A_0(1+b\log g)\rceil$ tail terms. The number of changed denominators in the core relative to $J_N$ is $O(\sqrt{X(1+b\log g)})$, including the change in block length. Their product bounds the error denominator. We may take
$$
H=B\sqrt{X(1+b\log g)}\log X
$$
with absolute $B\ge1$. For all sufficiently large $X$ we have $F(\sqrt X)\le KH$ and $H\le\gamma X/2$, uniformly over $b$ and $g$.

Furthermore $\Phi(H)\ll\sqrt{X(1+b\log g)}$. Indeed, for fixed $D>3B$, $d=D\sqrt{X(1+b\log g)}$ is at most $X^{2/3}$ for sufficiently large $X$. Thus $F(d)\ge d(\log X)/3>H$. Also $R=Y\log(eX/Y)\ll g\sqrt X\log X$, so $R/H\ll g$. If $R\le H$, the trivial part of the lemma already gives the theorem. Otherwise (A) applies with $L=O(1+\log g)$. For fixed $b$ and sufficiently large $g$,
$$
C^{Q+1}\binom{L+Q}{Q}\le g^{O(b\log(2/b))}.
$$
This follows from $\binom{L+Q}{Q}\le(e(L+Q)/Q)^Q$ and $Q\asymp b\log g$ in this range. Choose $b$ small enough for this exponent to be at most $\varepsilon/2$. The remaining $\sqrt{1+b\log g}$ is $O_\varepsilon(g^{\varepsilon/2})$. Bounded $g$ is covered by enlarging the implied constant. This proves Theorem 1.

## 2. A lower bound for the denominator at each rank

**Theorem 2.** Fix $A>0$. There are positive constants $c,C,b$ with the following property. For any integer $r\ge1$, outside $O_A(Xe^{-br})$ starts $N$ in $[X,2X]$, every representation of length at most $(e-1)N+A\log N$, with denominators $y_1>y_2>\cdots$ in decreasing order, satisfies
$$
\log y_j\ \ge\ \frac{N}{\log N}\exp(-Cj)
\qquad \bigl(r\le j\le c\log X\bigr).
$$
This applies to every shortest representation if $A$ is a sufficiently large fixed constant, by §5 of the main paper.

**Proof.** Put $t_m=Xe^{-m}/\log X$ for integers $m_0\le m\le\frac13\log X$, with $m_0$ a sufficiently large constant. Fix $0<\eta<1$. We show that there are $O_{A,\eta}(Xe^{-(1-\eta)m})$ starts admitting a short representation with at most $a m$ terms above $\exp(t_m)$, where $a>0$ is sufficiently small in terms of $\eta$ and $A$.

Choose one such representation for each bad start. Take the core through $\exp(t_m)>20X$. Equation (13) allows
$$
H=B_A Xe^{-m},\qquad R=F(X)=X,
$$
since $Xe^{-m}\ge X^{2/3}$ and $t_m\log X=Xe^{-m}$. Increasing $m_0$ gives $H\le\gamma X/2$, and $F(\sqrt X)\le KH$ holds uniformly for large $X$. Hence (A) applies with $L=O(m+1)$, $Q=\lfloor a m\rfloor$ and $\Phi(H)\le H$. Choosing $a$ so that $O(a\log(2/a))\le\eta$ in the same binomial estimate as before, and then $m_0\ge2/a$, proves the claim. The sum over all $m\ge s$ is $O_{A,\eta}(Xe^{-(1-\eta)s})$. Thus outside one such set the count exceeds $a m$ at every admissible scale $m\ge s$ and for every short representation.

Take $\eta=1/2$. For rank $j$ use $m=m_0+\lceil 2j/a\rceil$. Choose $c$ sufficiently small so this integer lies in the range above whenever $j\le c\log X$ and $X$ is large. There are more than $j$ terms above $\exp(t_m)$. Take $s=m_0+\lceil2r/a\rceil$. Since $X/\log X\ge N/(2\log N)$, increasing $C$ absorbs both the factor of two and the additive constant in $m$. This gives Theorem 2.

**Moving thresholds.** In particular, for any function $g(N)\to\infty$ with $g(N)\le N^{1/4}$, for almost every $N$ every such representation has $\gg_A\log g(N)$ denominators above
$$\exp\!\left(\frac{N}{g(N)\log N}\right).$$
To see this, take $m=\lfloor\log g(N)-\log 2\rfloor$ and start the simultaneous estimate at the smallest such $m$ on the dyadic interval. The minimum tends to infinity even without monotonicity. Then $t_m\ge N/(g(N)\log N)$ and $m\le\frac13\log X$ for large $X$. For faster functions one can replace $\log g(N)$ in the count by $\min(\log g(N),\frac14\log N)$, using monotonicity in the threshold.

At fixed $r$ Theorem 2 gives a quantitative bound on an exceptional proportion. It does not give density one at the threshold $\exp(\delta N/\log N)$ with fixed $\delta>0$ for a growing number of terms. The earlier product theorem already forces one term there when $\delta$ is small relative to $A$. [tienxion, Theorem 1](https://github.com/tienxion/ai-erdos/blob/f617fef443d3cdd94d23243f664d4c3b4d990881/erdos295_reviewed_lower_bounds.pdf)

## 3. Long intervals with no exceptional starts

**Theorem 3.** For every $0<\theta<1$ there is $c_\theta>0$ such that, for almost every integer $N$, **every** integer $n$ in $[N,N+N^{1-\theta}]$ satisfies $D(n)>c_\theta\log n$.

**Cover.** For each $0<\delta<1/4$ there is $b_\delta>0$ such that the bad starts $D(n)\le b_\delta\log n$ in $[X,2X]$ lie in $O_\delta(X^\delta)$ intervals of diameter $O_\delta(X^{1/2+\delta})$. To see this, retain the terminal intervals in the proof of (A), using the core through $20X$ and $Y=X$. For $D(n)\le b_\delta\log n$ there are $Q=O(1+b_\delta\log X)$ tail terms, $L=O(\log X)$ labels, and $\Phi(H)\ll\sqrt{X\log X}$. Each profile produces at most $C^Q$ terminal intervals, each of diameter at most $C^{Q+1}\Phi(H)$ by (10) and the base estimate. Thus the number of intervals is at most $C^Q\binom{L+Q}{Q}$. Choose $b_\delta$ sufficiently small to make both stated bounds hold. This proof includes profiles with no active group.

If a window starting at $N\in[X,2X]$ meets a bad start, that start lies in $[X,4X]$. Apply the cover to $[X,2X]$ and $[2X,4X]$. Extend each covering interval to the left by $(2X)^{1-\theta}$. There are at most
$$
O_{\delta,\theta}(X^{1/2+2\delta}+X^{1-\theta+\delta})
$$
integer starts in the resulting union. Taking $\delta<\min(1/4,\theta)$ gives $o(X)$ and summing dyadically proves Theorem 3 with $c_\theta=b_\delta$.

**Nearly linear windows.** Let $2\le g\le\sqrt X$ and $W=X/g$. For each $0<\varepsilon<1$ some $c_\varepsilon>0$ satisfies
$$
\#\{N\in[X,2X]\cap\mathbb Z:\text{some integer }n\in[N,N+W]
       \text{ has }D(n)\le c_\varepsilon\log g\}
   \ll_\varepsilon X g^{-1+\varepsilon}.
$$
Thus even when $g$ tends to infinity arbitrarily slowly, almost every window of length $X/g$ contains **no** such cutoff. For example, taking $g=\log X$ and $\varepsilon=1/2$ gives a lower bound $c\log\log X$ at every cutoff of the window, apart from an $O(1/\sqrt{\log X})$ fraction of starting positions.

To prove this, use (A) on each of the two blocks with left endpoint $Z=X$ and $Z=2X$. In this paragraph $F$ and $\Phi$ are formed with $Z$ in place of $X$. For starts with $D(n)\le b\log g$ take the core through $20Z$, $Q=O(1+b\log g)$, and **increase** its error allowance to
$$H=\max\{F(W),\, B\sqrt{Z(1+b\log g)}\log Z\}.$$
Here $B$ is the constant from Theorem 1. We have $F(\sqrt Z)\le KH$. For $g$ above a sufficiently large absolute constant, $F(W)/Z\le(1+\log(2g))/g$ and $H\le\gamma Z/2$ uniformly for large $X$. Bounded $g$ follows by counting all starts. Since $F(W)\ge W$, the number of labels is $O(1+\log g)$. By the inverse bound in the proof of Theorem 1 and $W\ge\sqrt X$,
$$\Phi(H)\ll W\sqrt{1+b\log g}.$$
Retaining the terminal intervals in (A) gives at most $C^Q\binom{L+Q}{Q}$ intervals, each of diameter at most $C^{Q+1}(1+\Phi(H))$. For fixed $\varepsilon$, choose $b$ so small that the interval count and the diameter factor $C^{Q+1}$ are each $O_\varepsilon(g^{\varepsilon/3})$. Also $\sqrt{1+b\log g}\ll_\varepsilon g^{\varepsilon/3}$. Extend each interval left by $W$. The total number of integer starting points covered is $O_\varepsilon(Wg^\varepsilon)$, as asserted.

In fact the conclusion holds simultaneously for every $G\le g\le\sqrt X$ outside $O_\varepsilon(XG^{-1+\varepsilon})$ starting positions, for $G\ge2$. For the power of two $h\le g<2h$, the window has length at most $X/h$ and $\log g\le2\log h$. Halve the coefficient and sum the exceptional bounds over powers of two $h>G/2$.

**Dyadic sequences.** The set of $t\in[1,2]$ for which
$$
\liminf_{j\to\infty}\frac{D(\lfloor 2^jt\rfloor)}{\log(\lfloor 2^jt\rfloor)}=0
$$
has Hausdorff dimension zero. The uniform lower bound $D(N)\ge-O(1)$ excludes negative lower limits. Outside this set, the excess at every sufficiently late cutoff $\lfloor 2^jt\rfloor$ therefore exceeds a positive multiple of its logarithm, with the multiple allowed to depend on $t$. To prove the dimension claim, take $X=2^j$. The cover for $b_\delta$ induces $O_\delta(2^{\delta j})$ intervals in $t$, each of length $O_\delta(2^{-j(1/2-\delta)})$. Taking the integer part increases the necessary length by at most $2^{-j}$. Every $t$ in the displayed set belongs to infinitely many of these unions for each fixed $\delta>0$. Given any $s>0$, choose $\delta$ with $\delta<s(1/2-\delta)$. The sum over $j$ of the $s$-powers of the covering lengths is finite, so the limsup set has zero $s$-dimensional Hausdorff measure. Since $s$ was arbitrary, its dimension is zero. The threshold $b_\delta$ may depend on $\delta$.

These deductions are written proofs from (3), (4), and (6) of the main manuscript. The existing Lean results cover the inverse estimate and the finite packing induction. A [local Lean check](LocalHeight.lean) verifies the height comparisons and preservation of total mass under capping. The complete asymptotic theorems await independent review.
