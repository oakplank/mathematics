# Random partitions of additive bases and the lower-density variant of Erdős #741

Research preprint by Jacob Branch (@oakplank), with proof development and checks by Codex. Independent review is pending.

We construct an additive basis of order two for which almost every independent red–blue partition gives both self-sumsets lower density zero. One explicit partition of that very basis gives both positive lower density. In the other direction, independent partition works for every sufficiently sparse input. We identify a sharp scale for concentration of its sumset count.

Let $A\subseteq\mathbb N_0$, put $a(N)=|A\cap[0,N]|$, and write $d_*(S)=\liminf_{N\to\infty}|S\cap[0,N]|/(N+1)$. The lower-density variant of Erdős #741 asks whether $d_*(A+A)>0$ guarantees a partition into two sets with positive lower density in each self-sumset. We prove this for $a(N)=o(N/\log\log N)$ and give the best possible guaranteed fraction for this class. This includes sparse additive bases of order two, which represent every sufficiently large integer as a sum of two elements. Ilia Pauzner, using Gemini, gave a negative answer for arbitrary $A$ on October 29, 2026. His construction has $d_*(A+A)\ge3/256$ and forces one class of every partition to have a self-sumset of lower density zero. [Pauzner's statement and proof](https://github.com/ilpauzner/formal-conjectures/blob/aa88a549a5c17fce7cc97aef62949ebab69e2fb9/FormalConjectures/ErdosProblems/741.lean#L932) | [Formal statement](https://github.com/google-deepmind/formal-conjectures/blob/ea8e3e198ded6fc73efb7f5653b74b28ac4ae1a8/FormalConjectures/ErdosProblems/741.lean) · [Related density results, especially remark 5.3](https://www.ulam.ai/research/erdos741.pdf)

## The partition theorem

Independently color each element of $A$ with one of $r$ colors, using probabilities $p_1,\ldots,p_r>0$ that sum to one. Write $A_i$ for color $i$. If $a(N)=o(N/\log\log N)$, then almost surely, simultaneously for every $i$,

$$
d_*(A_i+A_i)\ge p_i^2 d_*(A+A).
$$

In fact the count follows its exact expectation with error $o(N)$ at every cutoff. Write $m_n$ for the number of unordered representations $n=a+b$ with $a<b$ in $A$, and $\ell_n=1$ if $n=2a$ for some $a\in A$, or zero otherwise. Then almost surely

$$
|(A_i+A_i)\cap[0,N]|=\sum_{n=0}^N\big[1-(1-p_i)^{\ell_n}(1-p_i^2)^{m_n}\big]+o(N).
$$

**Proof.** Fix a color of probability $p$. For fixed $n$, two different unordered representations use disjoint summands. Each summand has only one possible partner, $n-a$. The diagonal representation succeeds with probability $p$, and each other one with probability $p^2$. The displayed summand is therefore the exact coverage probability. A represented integer has coverage probability at least $p^2$.

Fix $K\ge1$. For each $n$, select at most $K$ representations, ordered by their smaller summand. Let $L_N$ count the integers through $N$ covered by at least one selected representation. Let $U_N$ count the covered integers with at most $K$ representations and *all* integers through $N$ with more than $K$ representations. If $X_N$ is the actual count, then $L_N\le X_N\le U_N$ and

$$
\mathbb E(U_N-L_N)\le(N+1)(1-p^2)^K.
$$

For each input $v\in A\cap[0,N]$, let $d_v$ count the selected representations through $N$ containing $v$. Changing its color changes either bounding count by at most $d_v$. Since the partner of $v$ determines the represented integer, $d_v\le a(N)$. Also $\sum_v d_v\le2K(N+1)$, so $\sum_v d_v^2\le2K(N+1)a(N)$. For $Y=L_N$ or $U_N$, the bounded-differences inequality gives, when $a(N)>0$,

$$
\Pr(|Y-\mathbb EY|>\eta(N+1))\le 2\exp\!\left[-\frac{\eta^2(N+1)}{K a(N)}\right].
$$

Take $N_j=\lfloor(1+\epsilon)^j\rfloor$ for fixed $\epsilon>0$. Since $(N_j+1)/a(N_j)$ grows faster than $\log j$, these probabilities are summable for every fixed $K,\eta>0$. Borel–Cantelli, followed by a countable choice of $\eta\downarrow0$, gives $Y-\mathbb EY=o(N_j)$ on this mesh. Both $Y$ and its expectation have increments between zero and one at every integer. Hence the normalized error between adjacent mesh points has limsup at most $\epsilon$. Intersecting the probability-one events for $\epsilon=1,1/2,1/3,\ldots$ proves $Y-\mathbb EY=o(N)$ at all cutoffs. Intersect over all $K$ and colors. The sandwich and its expectation gap bound now give $\limsup |X_N-\mathbb EX_N|/(N+1)\le(1-p^2)^K$ for every $K$. Let $K\to\infty$. This proves both claims. [McDiarmid, *On the method of bounded differences*](https://doi.org/10.1017/CBO9781107359949.008)

## The constant is sharp

For $r$ equal color probabilities the guaranteed fraction is $1/r^2$. Consider $D$ consisting of numbers whose base-four digits are all zero or one, and take $A=D\cup 2D$. Every integer has a unique representation $d+e$ with $d\in D$ and $e\in2D$, by splitting each base-four digit into its two binary bits. In particular $A+A=\mathbb N_0$. Also $a(N)=O(\sqrt{N+1})$. This classical pair of digit sets appears in the earlier work on #741. [Construction and prior use](https://www.ulam.ai/research/erdos741.pdf)

Consider *any* partition into $r$ colors. For $0\le n<4^m$, write $x_i$ and $y_i$ for the fractions of $D$ and $2D$ in this interval given color $i$. Each set has $2^m$ members, and their cross sums are all distinct and cover the interval. Consequently there are exactly $x_i y_i 4^m$ cross sums of color $i$. There are at most $3^m$ further sums from $D+D$, since base-four digits in these sums are zero, one or two. There are at most another $3^m$ from $2D+2D$, by doubling the analogous sums. Hence the color-$i$ fraction lies between $x_i y_i$ and $x_i y_i+2(3/4)^m$. Cauchy–Schwarz gives $\sum_i\sqrt{x_i y_i}\le1$, so some $i$ has $x_i y_i\le1/r^2$ at each $m$. A fixed color has this property infinitely often. Its lower density is at most $1/r^2$. Together with the theorem this gives the exact best possible simultaneous lower bound on this example.

## The sparsity threshold for concentration is sharp

There is a set $A$ with $a(N)=\Theta(N/\log\log N)$ and $d_*(A+A)>0$ for which the red self-sumset count in an independent fair coloring differs from its expectation by a positive multiple of $N$ infinitely often, almost surely. In fact this holds for every deterministic choice of reference counts. This gives a matching threshold for the expectation formula as a uniform assertion about all sets of that size. It does not rule out a specially chosen partition with positive lower densities.

**Construction.** For $j\ge1$, take $M_j=10^j$, $k_j=\lfloor\log_2(j+1)\rfloor$ and $t_j=\lfloor M_j/k_j\rfloor$. Write $M,k,t$ for the values at a given stage. Include only the sets

$$
C_j=4M+\{0,\ldots,k-1\},\qquad B_j=5M+k\{0,\ldots,t-1\}
$$

in $A$, taking the union over all stages. Their cross sums are exactly the $kt$ consecutive integers $J_j=[9M,9M+kt-1]$, each appearing once. Every earlier element is smaller than $0.6M$, so an earlier element plus any element through stage $j$ is smaller than $6.6M$. Subsequent elements exceed $10M$. Also $C_j+C_j$ lies below $9M$, and $B_j+B_j$ begins at $10M$. Hence every representation of a target in $J_j$ uses its unique pair in $C_j\times B_j$.

Every cutoff $10M_j\le N<10M_{j+1}$ includes $J_j$, which has $M_j-O(k_j)$ points. Thus $d_*(A+A)\ge1/100$. In the same range, all $t_j$ grid points from stage $j$ have appeared, and no point after stage $j+1$ has appeared. The sum of the stage sizes through $j+1$ is $O(M_j/k_j)$. Indeed the first $\lfloor j/2\rfloor$ stages contribute $O(10^{j/2}+j^2)$, and the remaining grid sizes are bounded by a geometric sum divided by $k_{\lfloor j/2\rfloor}\asymp k_j$. This proves the asserted $\Theta$ bound since $\log\log N\asymp\log j$.

**Almost sure deviation.** Put $N_j=10M_j-1$. Reveal the previous colors and the colors of the new grid $B_j$. With conditional probability tending to one given the previous stages, at least $t/3$ grid points are red, by the binomial variance bound. On that event, compare the extreme assignments of the $k$ new anchors, all blue and all red. The latter gains at least $kt/3$ red sums on $J_j$ and loses none elsewhere. For any deterministic reference $u_j$, one of these assignments therefore gives $|X_{N_j}-u_j|\ge kt/6$. Each assignment has conditional probability $2^{-k}\ge1/(j+1)$. For all large $j$, the conditional chance of deviation given the preceding stages is at least $1/(2(j+1))$. Successive conditioning bounds the chance of avoiding it from $j=l$ through $h$ by $\prod_{j=l}^h(1-1/(2(j+1)))$, which tends to zero. Almost surely the deviation occurs infinitely often. Since $kt/N_j\to1/10$, its normalized size has limsup at least $1/60$. Taking $u_j=\mathbb EX_{N_j}$ proves the claim.

## An exact basis where almost every partition fails the lower-density question

There is a set $A$ with $A+A=\mathbb N_0$ for which independent fair coloring gives **both self-sumsets lower density zero almost surely**. More generally this happens to every color for any finite independent coloring with fixed probabilities strictly between zero and one. The same set admits an explicit partition with both lower densities positive. Thus a proof by independent coloring with fixed probabilities cannot cover all inputs in #741.

Start with $[0,2]\subset A$ and cutoff $X=2$. At stage $j\ge1$, put $L=4(X+1)$ and $k=\max(4,\lfloor\sqrt{\log(j+1)}\rfloor)$. Add the two intervals $[X+1,L-1]$ and $[kL,kL+L-1]$. Also add the two points $sL$ and $sL-X-1$ for each $1\le s<k$. Call these $2(k-1)$ distinct points the anchors of the stage. Set the new cutoff to $2kL-1$ and repeat. No later stage changes the set through that cutoff.

Every integer through each cutoff has a representation. Integers from $X+1$ to $L-1$ use zero. In $[L,kL)$ write $n=sL+v$, $0\le v<L$. For $v>X$, use $sL$ and $v$. For $v\le X$, use $sL-X-1$ and $v+X+1\in[X+1,L-1]$. Above this range write $n=kL+sL+v$, with $0\le s<k$, $0\le v<L$, and use $kL+v$ with $sL$ (using zero if $s=0$).

Fix a color with probability $p\in(0,1)$. This color misses all anchors in a given stage with probability $(1-p)^{2(k-1)}$. The stages use disjoint anchors. The sum of these probabilities diverges because $k=o(\log j)$, so for large $j$ each term is at least $1/(j+1)$. By the independent Borel–Cantelli lemma the color misses all anchors infinitely often, almost surely. At each such stage every element of the color through the new cutoff lies in residues $[0,L-1]$ modulo $kL$. This includes the entire old set, since $X<L$. All self-sums of that color through the cutoff have residues in $[0,2L-2]$. In the interval $[0,2kL-1]$ their fraction is therefore less than $2/k$. As $k\to\infty$, the lower density is zero. Intersect the probability-one events for every color.

For the promised deterministic partition, alternate the colors of the primary anchors $sL$ by parity of $s$, and color the interval $[X+1,L-1]$ by integer parity. The primary anchors lie outside this interval. Give all remaining points either color. For large $L$ this interval contains at least $L/4$ elements of each color. For every integer $4\le s\le k$, at least $\lfloor(s-1)/2\rfloor$ of the earlier primary anchors have each color. Translating the same-color interval elements by these primary anchors gives disjoint sets below $sL$. Each color therefore represents at least $sL/16$ integers below $sL$. In particular at the stage end each color represents at least $kL/16$, or $1/32$ of the cutoff interval. For $X<N<4L$ the previous stage-end count still applies, and $4L=16(X+1)$. For $4L\le N<kL$ use $s=\lfloor N/L\rfloor$, and for $kL\le N<2kL$ use $s=k$. These bounds give positive lower density for both colors.

The same basis rules out thinning to any subset of density zero. Let $B\subseteq A$ and consider $W=kL-1$, immediately before the upper interval. At this cutoff each element lies below $L$ or belongs to the set of at most $2k$ anchors. Two elements below $L$ give fewer than $2L$ sums. A low element with an anchor gives at most $2k|B\cap[0,L)|$ sums, and two anchors give at most $4k^2$. Dividing by $kL$ and passing to these cutoffs yields

$$d_*(B+B)\le 2\liminf_j |B\cap[0,L_j)|/L_j \le 2\,\overline d(B),$$

where $L_j$ is the stage parameter and $\overline d$ denotes upper asymptotic density. Here $k\to\infty$ and $k/L\to0$ since $L$ grows at least geometrically. Thus every subset $B$ of this basis with positive lower density in $B+B$ must itself have positive upper density.

## Relation to a known dense basis

Alexeev, Putterman, Sawhney, Sellke and Valiant constructed an asymptotic basis with special intervals. Write $Q=5^{k-1}$, $c_k=4Q$, $B_k=[5Q,6Q-1]$, and $J_k=[9Q,10Q-1]$. Each $n\in J_k$ has exactly one unordered representation, $c_k+(n-c_k)$, where $n-c_k\in B_k$. Up to $N_k=10Q-1$ no later stage occurs. [Original paper, section 3](https://arxiv.org/abs/2603.29961) · [Explicit construction and lemma 4.2](https://www.ulam.ai/research/erdos741.pdf)

In an independent fair two-coloring of this basis, let $X_{N_k}$ count the red self-sumset through $N_k$. For any deterministic sequence of real numbers $t_k$, almost surely $|X_{N_k}-t_k|\ge Q/6$ infinitely often. Indeed, reveal the colors of this stage except $c_k$. With conditional probability tending to one given earlier stages, at least $Q/3$ of the $Q$ elements of $B_k$ are red, by the binomial variance bound. Changing $c_k$ from blue to red then adds at least $Q/3$ distinct sums in $J_k$ and deletes no red sum. At least one of the two equiprobable values of $X_{N_k}$ is at distance at least $Q/6$ from $t_k$. Conditional on the earlier stages, the chance of such a deviation is therefore at least $1/3$ for all large $k$. The chance of avoiding it in $h$ consecutive stages is at most $(2/3)^h$ by successive conditioning. The deviation occurs infinitely often almost surely. In particular the expectation formula with $o(N)$ error fails on this basis.
