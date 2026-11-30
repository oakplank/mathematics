# A uniformly sparse additive basis that resists every partition

Jacob Branch (@oakplank), with proof development and checks by Codex. Research draft, 29 November 2026.

**Theorem.** There exists a set $A$ of nonnegative integers with all three properties below.

1. Every nonnegative integer is the sum of two elements of $A$. An element may be used twice.
2. The fraction of elements of $A$ in an interval of length $m$ tends to zero as $m$ tends to infinity, uniformly over the location of that interval. This is upper Banach density zero.
3. In every red–blue coloring of $A$, some color has a self-sumset of lower asymptotic density zero. In other words, for that color there are arbitrarily large cutoffs at which its sums cover an arbitrarily small fraction of the integers so far.

Pauzner, with Gemini, already disproved the lower-density version of Erdős #741. His proof obtains a lower density of at least $3/256$ for the unrestricted sumset. We use his idea of testing groups of anchors in successive intervals. The construction below gives exact coverage and a uniformly sparse basis. Alexeev, Putterman, Sawhney, Sellke and Valiant constructed a basis for which some color has gaps of unbounded length in every coloring. Their basis contains $[5Q,6Q-1]$ at every scale $Q=5^j$. Its positive lower density permits a split by alternating elements in increasing order, in which both self-sumsets have positive lower density. [Pauzner's proof and write-ups](https://github.com/google-deepmind/formal-conjectures/pull/7679) · [Alexeev et al., §3](https://arxiv.org/html/2603.29961v1#S3) · [Erdős #741](https://www.erdosproblems.com/741)

## A finite set of residues

Fix an integer $t\ge1$, put $q=7^t$, and take $D$ to be the residues whose $t$ base-seven digits all lie in $\{0,1,3\}$. In the cyclic group $G=\mathbb Z/q\mathbb Z$,

$$D-D=G,\qquad |D|=3^t,\qquad |D+D|=6^t.$$

The possible one-digit differences include every integer from $-3$ to $3$. Balanced base seven with $t$ digits gives all $q$ residues. The one-digit sums are $0,1,2,3,4,6$ and never cause a carry.

In any coloring of the rows $G$, some color's rows $R$ satisfy $R+D=G$. Otherwise there exist $u,v$ such that $u-D$ is entirely red and $v-D$ entirely blue. Those two translates intersect because $D-D=G$.

## How to cover all sums in each test

Each stage starts at a cutoff $L$. All sums through $L$ already have representations. We also keep an explicit rule for continuing the preceding stage past $L$ that would represent every integer if used forever. Initially take $L=0$, $A=\{0\}$, and the continuation consisting of all positive integers. New elements of the stage always exceed $L$.

Choose one auxiliary anchor $u_r>L+t$ in each row $r\bmod q$. Choose them in increasing order, at least $t$ apart. Write $U=\max_r u_r$, $T=L+U$. Keep all elements of the previous continuation through $T$, then stop that continuation. This preserves coverage through $T$, since a representation of $n\le T$ can use only elements at most $T$. Set $E=[0,T]\cup\{u_r:r\in G\}$ and choose $k\ge \max(2,t(|E|+1))$. At this stage we count all of $E$ as possible exceptions, whether or not its members belong to $A$.

Plant $2k$ more anchors in each row. A **test** chooses a set of rows $R$ with $R+D=G$ and chooses $k$ of the $2k$ labeled anchors in each row of $R$. Enumerate every such test. The list is finite. Give each test $j$ a distinct prime $p_j>k$. Put $w_j=\lceil p_j/k\rceil$, $I_j=\{0,\ldots,w_j-1\}$.

An anchor in row $r$ has the form $r+qe$. For test $j$, prescribe $e\bmod p_j$ to be $0,w_j,\ldots,(k-1)w_j$ in label order on the $k$ chosen anchors of each selected row. Prescribe zero on every other anchor. The Chinese remainder theorem realizes these prescriptions for every anchor at once. Add multiples of the product of the primes to each $e$ in turn so all anchors exceed $T+t$, are distinct, and are spaced by at least $t$ from one another. Denote their largest value by $M$ (also larger than $U$).

For test $j$ use the following periodic set of integers as possible second summands:

$$F_j=\{d+qe: d\in D,\ e\bmod p_j\in I_j\},$$

where $d$ is represented in $[0,q-1]$. Every integer $n$ is a sum of a chosen anchor and a member of the two-sided periodic set $F_j$. Indeed, write its row as $r+d$, where $r\in R$ and $d\in D$. For this fixed row pair, subtract the carry $\lfloor(r+d)/q\rfloor$ from the required quotient. The intervals $\ell w_j+I_j$, $0\le\ell<k$, cover all residues modulo $p_j$ since $kw_j\ge p_j$. The selected anchor for that $\ell$ gives $n-a\in F_j$.

Choose $X_0>T+2M$. Add to $A$ every multiple of $q$ in $(L,X_0+M]$. Every $T<n\le X_0+M$ is represented by $u_r+(n-u_r)$, using $r=n\bmod q$ and $n-u_r>L$. This accounts for the interval before the first test.

Choose successive integers $X_j$ so large that

$$X_j> 4t(X_{j-1}+M+1),\qquad qp_j\mid(X_j+1).$$

For test $j$ add $F_j\cap(X_{j-1},X_j+M]$. This represents every $n$ with $X_{j-1}+M<n\le X_j+M$ because the chosen anchor $a$ satisfies $0<a\le M$ and $X_{j-1}<n-a\le X_j+M$. The represented intervals join without gaps. For the last test, freeze the construction at its nominal endpoint $L'=X_j$ and keep the rest of its periodic rule as the next continuation. The known representations below $L'$ use no element above $L'$. This verifies the induction hypothesis for the next stage. Iterate for $t=1,2,\ldots$.

## What any coloring loses

Given a red–blue coloring of the final set, assign each row a color occurring on at least $k$ of its $2k$ planted anchors. Break ties arbitrarily. The finite residue argument gives a set $R$ of one row color with $R+D=G$. Some test $j$ selects $k$ anchors of that color in every row of $R$. Examine the **other** color at $N=X_j$.

Both summands of a sum up to $N$ belong to the part already constructed at that cutoff. If both are at most $X_{j-1}+M$, they produce at most $2(X_{j-1}+M)+1$ possible sums. Otherwise the larger one is a current filler in $F_j$. There are three possibilities for its partner.

- Every filler introduced in this stage, including a preparatory multiple of $q$, has row in $D$. Two such summands have row in $D+D$, giving fraction $(6/7)^t$.
- An opposite-color planted anchor is unselected. Its quotient is zero modulo $p_j$. The quotient of the sum is therefore in $I_j+\{0,1\}$ modulo $p_j$, allowing fraction at most $(w_j+1)/p_j$.
- A member of $E$ gives one translate of the filler rule. Each translate has fraction $|D|w_j/(qp_j)\le w_j/p_j$.

The period $qp_j$ divides $N+1$, so these periodic fractions are exact upper bounds on $[0,N]$. Since $p_j>k$ we have $w_j/p_j\le 2/k$. Including the small sums, the fraction covered by the other color is at most

$$\frac1{2t}+(6/7)^t+\frac{3+2|E|}{k}.$$

It tends to zero. At least one of the two colors is the other color at infinitely many stages. Its self-sumset therefore has lower density zero. Later stages insert nothing below the monitored cutoff.

## Why the basis is uniformly sparse

Separate the auxiliary and planted anchors from all fillers. The successive spacings between anchors tend to infinity: within stage $t$ the spacing is at least $t$, and its first anchor exceeds the previous stage's cutoff by at least $t$. Hence the anchor set has upper Banach density zero. Indeed, after discarding a finite prefix, every interval of length $m$ contains at most $1+m/s$ anchors for any fixed spacing bound $s$.

For fixed $s$, all fillers from stages $t\ge s$ have their low $s$ base-seven digits in $\{0,1,3\}$. The continued tail of a stage obeys its own filler rule. Early stages and the initial continuation contribute only finitely many integers. Thus the upper Banach density of all fillers is at most $(3/7)^s$, the density of a periodic set. Send $s$ to infinity and take the union with the anchor set. This proves the second property and completes the construction.

## How close can the basis come to the positive splitting theorem?

**Quantitative theorem.** Given any nondecreasing function $h(N)\to\infty$, the same three properties can hold with

$$|A\cap[0,N]|=O\!\left(\frac{N h(N)}{\log\log N}\right).$$

Here and below the estimate is for sufficiently large $N$. The function $h$ can grow arbitrarily slowly. In the other direction, a random fair split works whenever $|A\cap[0,N]|=o(N/\log\log N)$ and the unrestricted sumset has positive lower density. These results locate the transition up to an arbitrarily slowly growing factor. Whether a counterexample can meet a fixed constant times $N/\log\log N$ remains a separate question. [Positive splitting theorem and proof](lower-density.md)

We give the size details because a stage with too many auxiliary elements can destroy the claimed growth bound long before its monitored endpoint.

Number the stages by $i$. Let $L$ be the previous monitored endpoint. In the first stage use digit depth $d=1$. Subsequently keep the previous depth or raise it by one if the new modulus $q=7^d$ is at most $h(L)$ and at most $L$. The depths tend to infinity. After finitely many stages $q\le h(L)$ and $q\le L$. We use the digit sets above with this depth and take $k=(L+q+i+100)^3$. Thus $k$ is polynomial in $L$ eventually, since endpoints grow at least by a factor of two per stage.

Use $qk$ auxiliary anchors, one in each residue class modulo $qk$. Specifically, set $W=qk(iqk+2)^4$ and use

$$u_b=W+(iqk+1)b,\qquad 0\le b<qk.$$

They lie in $[W,2W]$, with spacing greater than $i$, and $W>L+i$. Write $Y=L+\max_b u_b$. Continue the preceding stage's last filler rule through $Y$. For preparation, add only multiples of $qk$ in $(L,X_0+M]$. The same row argument, now modulo $qk$, represents every $Y<n\le X_0+M$. The quantities $W$ and $Y$ are polynomial in $L$ for all sufficiently late stages.

Let $J$ be the number of tests. There are at most $(1+\binom{2k}{k})^q\le 2^{(2k+1)q}$ tests. Choose distinct primes by starting above $2k(Y+1)$ and taking each next prime at most twice the preceding bound, using Bertrand's postulate. Then $\log p_{\max}=O(J+\log(kY))$. With $\Pi=\prod_{j=1}^J p_j$, it follows that $\log\Pi=O(J(J+\log(kY)))$. Realize each original planted anchor's CRT prescription as before. Choose successive quotients from disjoint blocks of length $2\Pi$, leaving distance at least $\Pi$ between choices, starting above $Y+k^2q+i$. The largest planted anchor $M$ then satisfies $M=O(q(Y+k^2q+i+kq\Pi))$. In particular $\log\log(M+3)=O(kq)$. All planted anchors are inserted only at values at least $k^2q$, so their contribution up to any cutoff $N$ is at most $2N/k$.

Take $X_0$ to be the ceiling of $10k(J+1)(M+qp_{\max}+Y+1)$. Choose $X_j+1$ to be the least multiple of $qp_j$ that strictly exceeds $8(i+1)(X_{j-1}+M+1)$. These endpoints still give the exact representations and overlaps proved above. Since $X_j+1\le 30(i+1)(X_{j-1}+1)$, the final endpoint $L'=X_J$ satisfies

$$\log\log (L'+3)=O(kq). \tag{1}$$

Indeed $\log (L'+3)=O(\log(X_0+3)+J\log(i+2))$, and taking one more logarithm gives (1).

For the coloring obstruction, elements up to $L$ cost at most $(L+1)w_j/p_j$ at a bad endpoint. All further elements of the preceding continuation have their rows in the *preceding* digit mask, as do all current fillers on reduction modulo the preceding modulus. Sums of a current filler and either sort of filler therefore occupy at most the fraction $(6/7)^{d_{\rm prev}}$. The periods still divide $X_j+1$. Every auxiliary anchor has quotient between $0$ and $Y/q$ in the current rows. The quotient of its sum with a current filler lies in a single interval of at most $w_j+Y+2$ residues modulo $p_j$, regardless of which auxiliary anchor was used. Our lower bound on $p_j$ makes this fraction at most $4/k$. Unselected planted anchors have the original bound, and two small summands cost $O(1/i)$. Since $L/k\to0$, the blocked color's fraction tends to zero. The first stage can be ignored in this limit. The spacing of both sets of anchors still tends to infinity and all late fillers still satisfy the nested digit conditions, so the upper Banach density is zero.

It remains to count the input at *every* cutoff. Write $a(N)=|A\cap[0,N]|$. For $Y^2\le N\le L'$ we have $a(N)\le C N/k$ with an absolute constant $C$. To see this, the old elements through $Y$ contribute at most $Y+1\le 2N/k$. The preparatory multiples contribute at most $N/(qk)+1$. The auxiliary anchors contribute at most $qk\le W/k$ once any are present. The planted anchors satisfy the preceding $2N/k$ bound. Test fillers appear only for $N>X_0$. Each test interval of length $\ell$ contributes at most $2\ell/k+qp_{\max}$, by dividing the interval into periods. The sum of their lengths before $N$ is at most $N+J(M+1)$, including overlaps. The choice of $X_0$ absorbs the additive errors $Jqp_{\max}$ and $J(M+1)/k$ into $O(N/k)$. We also have $L'\ge Y^2$ because $M$ can be chosen at least $Y^2$ by starting the CRT blocks that much later; this polynomial adjustment preserves (1). Thus this estimate applies at every final endpoint.

For the transition $L\le N\le Y^2$, let $k_-$, $q_-$ and $p_-$ denote the previous stage's $k$, modulus and largest prime. Its endpoint bound gives $a(L)\le C L/k_-$. Its continued periodic set adds at most $2N/k_-+q_-p_-$. The preceding $X_0$ guarantees $q_-p_-\le L/k_-$. Preparation and both anchor families add $O(N/k+1)$ as above. We may choose $M\ge Y^2$ throughout, so the current tests start later. Hence $a(N)=O(N/k_-)$ on this transition, with an absolute constant independent of the number of stages.

On the later range $[Y^2,L']$, (1) gives $\log\log N=O(kq)$ and $q\le h(N)$. On the transition, $Y$ is polynomial in $L$, so $\log\log N\le\log\log L+O(1)=O(k_-q_-)$, with $q_-\le h(N)$. Multiplying the corresponding estimates for $a(N)/N$ by $\log\log N$ proves the claimed bound.

**Finite verification.** The Python checker tests every one of the 128 one-digit row colorings, realizes two tests on the same CRT anchors, and checks every sum through 172,951. The Lean lemma proves the row-color dichotomy for every additive commutative group satisfying $D-D=G$. The finite checker and Lean lemma cover parts of the proof. The stage growth and density arguments above are mathematical proofs on paper. [Finite checker](check_exact_basis_rows.py) · [Lean lemma](IntersectingTranslates.lean)
