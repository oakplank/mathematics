# Almost every binary factorial word has only simple 2-adic roots

Write $v=v_2$, $v(0)=\infty$, and choose independent fair bits $e_i\in\{0,1\}$ for $i\ge2$. Let
$$
b_i(X)=(X+1)\prod_{j=3}^i(X+j),\qquad
Q(X)=1+\sum_{i\ge2}e_i b_i(X).
$$
We allow either the infinite series or its truncation $Q_m$ at indices $i<m$. The reduced word is always odd at odd arguments. At even arguments it is analytic on the disc $-4+2\mathbb Z_2$: all Taylor coefficients of each $b_i$ are integral, and the valuation of its $k$th Hasse derivative at any point tends to infinity with $i$ for every fixed $k$. This follows by deleting at most $k$ factors from the consecutive list from $x+3$ through $x+i$, as in the [averaged root bound](weighted-roots.md). Thus all fixed-order Taylor coefficients converge, and on substituting $X=-4+2z$ the coefficient of $z^k$ is divisible by $2^k$. This produces a convergent restricted power series there.

**Theorem.** There are absolute constants $c,C>0$ such that for all sufficiently large $h$,
$$
\mathbb P(\exists r\in\mathbb Z_2:\ Q(r)=0,\quad v(Q'(r))\ge h)
\le C\exp(-ch/\log(h+2)).
$$
The same constants work for every truncation with $m\ge h$. In particular all the roots of the infinite reduced word are simple with probability one.

**Proof.** Put $B_h=\lceil12\log_2(h+2)\rceil$ and $D=h-3B_h-4$. For large $h$, $D>h/2$. The contribution of even roots $r$ for which $\max_{1\le i\le h}v(r+i)\le D$ is $h^{O(1)}2^{-h/2}$ by the mean root bound. Its proof also works for the infinite word: a high-slope root supplies a full parameter ball, the finite $h$-prefix is independent and uniform, and the same Strassmann bound holds since $Q(-4)\in\{1,-2,4\}$. The remaining roots satisfy $v(r+i)>D$ for some $1\le i\le h$. Since $Q$ is 1-Lipschitz on $\mathbb Z_2$ as a uniform limit of integral polynomials, such a root requires $v(Q(-i))>D$.

At $i=1$ the value is one. For $i\ge3$, let $F=(X+2)Q$. Then $F(-i)\equiv1\bmod(i-1)$ since each positive-index rising factorial has a factor $1-i$. All the terms indexed by $j\ge i$ vanish at $-i$. Therefore $Q(-i)=F(-i)/(2-i)$ is a nonzero ordinary integer. Also $|Q(-i)|\le4i!$ in the usual real absolute value: before vanishing, the original factorial products are $\pm(i-1)!/(i-j-1)!$, and $\sum_{k\ge0}1/k!<3$. If $i\le h/(8\log_2(h+2))$, this absolute bound is less than $2^D$ when $h$ is sufficiently large. Such an $i\ge3$ contributes nothing.

For the remaining $3\le i\le h$ and $2\le j<i$ the valuation satisfies
$$
v(b_j(-i))=v((i-1)!/(i-j-1)!)-v(i-2)\le j+\lfloor\log_2 i\rfloor.
$$
Indeed a block of $j$ consecutive positive integers smaller than $i$ contains at most $j/2^d+1$ multiples of $2^d$. As $j$ increases, the valuations of $b_j(-i)$ rise strictly at least once per two steps. Among the indices $2\le j<\min(i,D-\lceil\log_2 i\rceil)$ there are therefore at least $i/2-O(\log(h+2))$ distinct valuations below $D$. This holds because $D=h-O(\log h)$ and $i\le h$. Select one term for each distinct valuation. Their binary subset sums are pairwise distinct modulo $2^D$, by the lowest valuation in a nonzero difference. Condition on all other bits. At most one choice of the selected bits can give zero modulo $2^D$. It follows that
$$
\mathbb P(v(Q(-i))>D)\le h^{O(1)}2^{-i/2}.
$$
At $i=2$ the formula has a different form, $b_j(-2)=-(j-2)!$. The same distinct-valuation argument on $2\le j\le D$ gives $\mathbb P(v(Q(-2))>D)\le2^{-D/2+O(1)}$. All indices used here are less than $h$ for sufficiently large $h$, so the estimates hold for every permitted truncation.

It remains to sum over $i\ge h/(8\log_2(h+2))$. Their total contribution is at most $C\exp(-ch/\log(h+2))$, including the polynomial factor. This proves the bound. The event of a multiple root is contained in every event on the left side of the theorem, whose probabilities tend to zero.

**Original words.** With one more independent fair bit $e_1$, set $F(X)=1+\sum_{i\ge1}e_i\prod_{j=1}^i(X+j)$. It has no odd roots since all nonconstant terms have an even factor there. At an even argument a root requires $e_1=1$, since all terms from index two on have an even factor. For $e_1=1$ we have $F=(X+2)Q$. The bound above for $i=2$ implies $\mathbb P(Q(-2)=0)=0$. Consequently the forced root $-2$ is simple almost surely and the theorem handles all other roots. Hence the infinite original binary word also has only simple roots almost surely. Special fixed words can have multiple roots, such as $(X+2)^3$.
