# The sharp input growth threshold for lower-density splitting

Research draft, 29 November 2026. Jacob Branch (@oakplank), with proof development and checks by Codex.

**Theorem.** There is a set $A\subseteq\mathbb N_0$ such that

$$
|A\cap[0,N]|=O\!\left(\frac{N}{\log\log N}\right),
\qquad d_*(A+A)=\tfrac12 .
$$

The set $A$ has upper Banach density zero. For every partition $A=R\sqcup B$, one of $R+R$ and $B+B$ has lower asymptotic density zero.

The positive splitting theorem applies when the displayed growth bound is little-$o$. Thus replacing little-$o$ by big-$O$ makes that theorem false, even when the unrestricted sumset covers at least half of all integers in lower density. Pauzner and Gemini previously disproved lower-density splitting without this input growth bound. The exact-basis construction gives full coverage with an arbitrarily slowly growing extra factor in the bound for $|A\cap[0,N]|$. [Positive splitting theorem](lower-density.md) · [Pauzner’s earlier refutation](https://github.com/google-deepmind/formal-conjectures/pull/7679) · [Exact-basis construction](exact-basis.md)

## Construction

Use the quantitative stage construction in the [exact-basis proof](exact-basis.md), with the following choices. At stage $i\ge1$ take $q=2^i$, filler row set $\{0\}$ modulo $q$, previous monitored cutoff $L$, and $k=(L+q+i+100)^3$. Initially $L=0$ and the previous continuation is all positive integers. Successive cutoffs more than double, so $q\le L$ eventually.

Take one auxiliary anchor in every class modulo $qk$. Concretely put $W=qk(iqk+2)^4$, set $u_b=W+(iqk+1)b$ for $0\le b<qk$, and let $Y=L+\max_b u_b$. Continue the previous stage’s last filler rule through $Y$. Add the preparatory multiples of $qk$ on $(L,X_0+M]$, where $M,X_0$ are specified below. Every $Y<n\le X_0+M$ is represented. Subtract the auxiliary anchor of the same residue as $n$ modulo $qk$.

Plant $2k$ labeled anchors in each row modulo $q$. A test selects exactly $q/2$ rows and $k$ anchors per selected row. List all $J$ tests. For each test choose a distinct prime $p_j>2k(Y+1)$, successively at most doubling the preceding bound by Bertrand’s postulate. Put $w_j=\lceil p_j/k\rceil$ and $I_j=[0,w_j-1]$. When an anchor is written $r+qe$, assign its quotient $e$ the residues $0,w_j,\ldots,(k-1)w_j\pmod{p_j}$ in label order if it is selected, and zero otherwise. The Chinese remainder theorem imposes all these requirements simultaneously.

Set $\Pi=\prod_j p_j$ and choose consecutive anchor quotients from disjoint blocks of length $2\Pi$, with at least $\Pi$ unused between choices. Start above $Y^2+(qk)^2+i$. Let $M$ be the largest planted anchor. The anchors are separated by at least $i$, and the smallest exceeds both $Y^2$ and $(qk)^2$.

Choose $X_0=\lceil10kq(J+1)(M+qp_{\max}+Y+1)\rceil$. Let $X_j+1$ be the least multiple of $qp_j$ strictly exceeding $8(i+1)(X_{j-1}+M+1)$. The test fillers are

$$
F_j\cap (X_{j-1},X_j+M],\qquad
F_j=\{qe:e\bmod p_j\in I_j\}.
$$

At the last nominal endpoint $X_J$, freeze all input elements through $X_J$ and keep $F_J$ as the next continuation. Future stages add nothing below that endpoint. All choices are finite at each stage.

## Coverage at every cutoff

If $n$ lies in a selected row of test $j$, some selected anchor $a$ satisfies $n-a\in F_j$. Indeed the $k$ translates $\ell w_j+I_j$ cover every quotient modulo $p_j$. For $X_{j-1}+M<n\le X_j+M$ the difference also lies in the required interval. At the last nominal endpoint the same argument covers the selected rows indefinitely if the continuation is used. Thus the represented output splits into successive intervals with the following guarantees.

- On $(L,Y]$ the previous continuation covers every member of its selected rows. The initial continuation covers all integers.
- On $(Y,X_0+M]$ preparation covers every integer.
- On each test interval $(X_{j-1}+M,X_j+M]$ the selected half of all rows is covered. End the last such interval at $X_J$. The next continuation starts there.

In an interval of length $s$, half the residue classes modulo $q$ cover at least $s/2-q$ integers, including for a partial interval ending at an arbitrary cutoff. The corresponding modulus in the transition is the preceding $q$. Every completed piece at stage $i$ has length at least $iq$, for all sufficiently large $i$, by the choices of $W,X_0,X_j$. On all completed pieces after any given stage $i_0$, the total rounding loss is therefore at most $N/i_0$ through cutoff $N$. The final partial piece costs at most one additional $q$. At cutoffs in stage $i$, $q/N\le q/L\to0$, since the preceding cutoffs grow by factors tending to infinity while $q$ only doubles. The finitely many earlier pieces cost $O_{i_0}(1)$. Letting $N\to\infty$ and then $i_0\to\infty$ proves $d_*(A+A)\ge1/2$.

## Failure of every partition

Color each row by a color appearing at least $k$ times among its planted anchors. At least $q/2$ rows have the same color. Some test selects $k$ anchors of that color in each of those rows. At its endpoint $N=X_j$, consider the other color. If both summands are at most $X_{j-1}+M$, their sums cost $O(N/i)$ places. Otherwise the larger summand is in $F_j$. Its possible partners give the following bounds, measured as fractions of $[0,N]$.

- Every current filler, and every element of the previous periodic continuation above $L$, is zero modulo the preceding $q_-=2^{i-1}$. Their sums with $F_j$ cost at most $1/q_-$ for $i\ge2$.
- An opposite-color planted anchor is unselected, with quotient zero modulo $p_j$. Its sum has quotient in $I_j$, at cost at most $2/k$ over all rows.
- Auxiliary anchor quotients lie between zero and $Y/q$. All their sums with $F_j$ therefore have quotient in one interval of at most $w_j+Y+1$ residues, at cost at most $4/k$.
- The remaining partners belong to $[0,L]$. Each gives one translate of $F_j$, of density $w_j/(qp_j)\le2/(qk)$.

The relevant periods divide $N+1$, so there is no incomplete-period error. The sum of the bounds tends to zero because $i,q,k\to\infty$ and $L/k\to0$. At least one color is the other color in infinitely many stages. Its self-sumset has lower density zero. The successive anchor spacings tend to infinity. For any fixed $s$, all but finitely many fillers are multiples of $2^s$. These two facts give upper Banach density zero for $A$.

These bounds also give the reverse inequality for the density of the unrestricted sumset. At any chosen test endpoint, a sum of a selected anchor and a current filler lies in a selected row. Every other sum is counted by the same bounds above, including sums with any unselected anchor of either color. The selected rows occupy exactly half of $[0,N]$. Thus along those endpoints the unrestricted fraction is at most $1/2+o(1)$.

More generally one can prescribe $d_*(A+A)=\alpha$ for any fixed $0<\alpha\le1/2$. At sufficiently late stages test all subsets of $\lfloor\alpha q\rfloor$ rows. A row majority still supplies a monochromatic test. The coverage proof then has fraction $\lfloor\alpha q\rfloor/q$ at stage $i$, tending to $\alpha$. The endpoint upper bound uses the same fraction. The input estimates are unchanged.

## Size of the input

There are at most $(1+\binom{2k}{k})^q\le 2^{(2k+1)q}$ tests. We have $\log p_{\max}=O(J+\log(kY))$ and $\log\Pi=O(J(J+\log(kY)))$. The largest anchor $M$ is at most $q$ times $O(Y^2+(qk)^2+i+kq\Pi)$. The endpoint recurrence gives $\log(X_J+3)=O(\log(X_0+3)+J\log(i+2))$. Since $k$ and $Y$ are polynomial in $L$ eventually, these estimates give

$$\log\log(X_J+3)=O(kq).$$

For $Y^2\le N\le X_J$, the old input through $Y$ costs at most $Y+1=O(N/(qk))$, since $Y\ge qk$. The preparatory multiples cost at most $N/(qk)+1$. The $qk$ auxiliary anchors have minimum $W\ge(qk)^2$, and the $2qk$ planted anchors have minimum at least $(qk)^2$, so either family costs $O(N/(qk))$ at every cutoff where it appears. If test fillers have appeared, then $N>X_0$. On any interval of length $s$ one test contributes at most $2s/(qk)+qp_{\max}$, since only the zero row is used. The sum of the clipped interval lengths is at most $N+J(M+1)$. The two total error terms are $O(N/(qk))$ by the choice of $X_0$. Thus throughout this range, including at the endpoint, $|A\cap[0,N]|=O(N/(qk))$ with an absolute constant.

For the early transition $L\le N\le Y^2$, write $q_-,k_-,p_-$ for the preceding modulus, anchor parameter and largest prime. The endpoint estimate just proved gives $O(L/(q_-k_-))$ old inputs. The previous continuation adds at most $2N/(q_-k_-)+q_-p_-$. The preceding choice of $X_0$ ensures $q_-p_-\le L/(q_-k_-)$. Current preparation and anchors add $O(N/(qk)+1)$. Current tests start above $Y^2$. Since $qk\ge q_-k_-$, the early range has $|A\cap[0,N]|=O(N/(q_-k_-))$. This uses the previous endpoint estimate with its absolute constant, so there is no accumulation of constants over stages. Finally $Y$ is polynomial in $L$, so $\log\log N\le\log\log L+O(1)=O(q_-k_-)$ on this transition. Combining the two ranges proves the claimed input bound.

**Finite check.** The checker tests every half-row subset for moduli 2, 4, and 8 at three choices of the anchor count and prime. It checks coverage and its lower bound at every prefix of each test interval, and counts the input on clipped intervals. [Reproduce the checks](check_sharp_splitting.py)
