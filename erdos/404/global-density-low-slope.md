# Low-derivative witnesses have small density on all starting classes

Let $\mu$ be Haar probability on $\mathbb Z_2$, and write $v=v_2$ with $v(0)=\infty$. Set $\pi_j(x)=\prod_{i=1}^{j}(x+i)$ and $\pi_0=1$. A finite binary word, padded by zeros, gives $S(x)=1+\sum_{j\ge1}e_j\pi_j(x)$. For integers $G\ge2$ and $L\ge0$ put
$$
A(G,L)=\{x\in\mathbb Z_2:\ \exists S,\quad v(S(x))\ge G,\quad v(S'(x))\le L\}.
$$

**Lemma.** Take $K=\lfloor\log_2G\rfloor$ and $L=\lfloor K/32\rfloor$. Then
$$\mu(A(G,L))=O(G^{-1/6}).$$
The constant is absolute. This includes the starting class $14\bmod16$. A bound for the complementary high-derivative case is needed to bound all witnesses. Durfee's main branch gives a stronger quantitative estimate outside that class. His alternate branch gives a global exponent of $1/80$. [Main branch, Corollary 11.30](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/note.md#L2183-L2187) · [Alternate branch, Theorem 11.7](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/note.md#L1973-L1982)

**Proof.** We may assume $K$ is large. Set $m=3K+12$. For any $x\in\mathbb Z_2$, $\pi_j(x)$ has at least $\lfloor j/2\rfloor$ even factors. Each product in $\pi'_j(x)$ omits just one factor. Thus for every $j\ge m$, both $\pi_j$ and $\pi'_j$ vanish modulo $2^K$ on $\mathbb Z_2$.

Partition $\mathbb Z_2$ by $a=x\bmod 2^K$ in $[0,2^K)$. Write $s(a)$ for the binary digit sum, and put
$$ n=2^K-a,\qquad t=n-1+s(a). $$
Every $x$ in this class satisfies $v(\pi_n(x))\ge t$. For $1\le i<n$ we have $v(x+i)=v(a+i)$, since $1\le a+i<2^K$. The last factor is divisible by $2^K$. Therefore
$$
v(\pi_n(x))\ge v((2^K-1)!)-v(a!)+K=n-1+s(a)
$$
by $v(b!)=b-s(b)$. This also holds if $x+n=0$. Since $s(a)\le a$, we have $t\le 2^K-1<G$. All later $\pi_j$ are multiples of $\pi_n$.

Discard the classes for which $n<m$ or $s(a)<K/4$. Their combined Haar measure is at most
$$ m2^{-K} + 2^{-[1-H_2(1/4)]K}, $$
because $s(a)$ has law $\operatorname{Bin}(K,1/2)$ and $\sum_{j\le K/4}\binom Kj\le2^{KH_2(1/4)}$. Here $H_2(u)=-u\log_2u-(1-u)\log_2(1-u)$. In every remaining class $n\ge m$ and $t\ge K$.

Call a prefix polynomial $P=1+\sum_{1\le j<m}e_j\pi_j$ eligible at $a$ if $v(P(a))\ge K$ and $\lambda=v(P'(a))\le L$. Every witness in that class has an eligible prefix, by the vanishing modulo $2^K$ proved above. Let $W_a$ count these prefixes. We claim
$$\sum_{a\bmod2^K}W_a\le 2^{m-1}m\,2^L.$$
Indeed, each prefix is a nonzero polynomial of degree less than $m$ (its value at zero is positive). At any eligible $a$ we have $v(P(a))\ge K>2L$. Strong Hensel lifting supplies a root $r\in\mathbb Z_2$ with $v(r-a)\ge K-\lambda\ge K-L$. This remains true if $P(a)=0$, by taking $r=a$. Each of the at most $m$ roots accounts for at most $2^L$ residue classes modulo $2^K$. Summing over the $2^{m-1}$ prefixes proves the claim.

At each retained $a$ and each eligible prefix, count all $2^{n-m}$ extensions $Q=1+\sum_{1\le j<n}e_j\pi_j$. If $S$ is a witness extending $Q$, then $v(Q(x))\ge t$ because $t\le G$ and every omitted term is divisible by $2^t$. Moreover $v(Q'(x))=\lambda$ everywhere in this residue class: the added derivative terms vanish modulo $2^K$ and $P'(x)\equiv P'(a)\bmod 2^K$. For distinct $x,y$ in the class, Taylor expansion with integral coefficients gives
$$v(Q(x)-Q(y))=v(x-y)+\lambda.$$
Indeed $v(x-y)\ge K>\lambda$, so the linear term has strictly lower valuation than all terms of order at least two. Thus the portion of this class on which $v(Q(x))\ge t$ has diameter at most $2^{-(t-\lambda)}$ in the 2-adic metric. If nonempty it is contained in a ball of Haar mass $2^{\lambda-t}$.

Summing over all retained classes, eligible prefixes, and extensions bounds the remaining Haar measure by
$$
\sum_a W_a\,2^{n-m}2^{L-t}
\le 2^{L+1-m-K/4}\sum_a W_a
\le m\,2^{2L-K/4}.
$$
Consequently the three terms are $O(K2^{-K})$, $O(2^{-[1-H_2(1/4)]K})$, and $O(K2^{-3K/16})$. Both $3/16$ and $1-H_2(1/4)$ exceed $1/6$; the latter comparison is equivalent to $3^9>2^{14}$. Since $2^K>G/2$, the lemma follows.

**Larger cutoff for a combined estimate.** Precisely the same proof, discarding $s(a)<\beta K$ instead, gives for any $0<\beta<1/2$ and $2L<K$
$$
\mu(A(G,L))\le m2^{-K}+2^{-[1-H_2(\beta)]K}+m\,2^{2L-\beta K}
$$
for all sufficiently large $K$. Taking $L=\lfloor K/5\rfloor$ and $\beta=7/16$ yields $O(G^{-1/1000})$. In fact Hoeffding's bound gives $\exp(-K/128)$ for the digit-sum term, and $7/16-2/5=3/80$ for the completion term. This choice leaves a larger derivative threshold for the estimates on the other words.

## Reduced words and a larger derivative threshold

**Lemma.** Let $G\ge2$, $K=\lfloor\log_2 G\rfloor$, and $H=\lfloor13K/64\rfloor$. All even $x$ for which some finite word $F$ satisfies $v(F(x))\ge G$ have $e_1=1$, since at even $x$ every term with index $i\ge2$ is even. Hence $F=(X+2)B$ with

$$B(X)=1+\sum_{i\ge2}e_i R_i(X),\qquad R_i(X)=\prod_{1\le l\le i,\ l\ne2}(X+l).$$

The Haar probability that there exists such a witness with $v(B'(x))\le H$ is $O(G^{-1/10})$. The derivative in this statement is that of the reduced word.

**Proof.** We may take $K$ sufficiently large. Write $a\in[0,2^K)$ for the residue of $x$, $n=2^K-a$ and $m=4K+8$. Discard $n<m$, costing at most $m2^{-K}$. This includes $a=2^K-2$ and the point $x=-2$. On each other even class $j=v(x+2)=v(a+2)<K$ is finite. Every reduced witness has $v(B(x))\ge G-j$. With $s(a)$ the binary digit sum, let $t'=n-1+s(a)-j$. The factors $x+i$ for $1\le i<n$ have the same valuations as $a+i$, and the last factor is divisible by $2^K$. Dropping $x+2$ from the product gives

$$v(R_n(x))\ge v((2^K)!)-v(a!)-j=t',\qquad t'\le2^K-1-j\le G-j.$$

This estimate still applies if $x+n=0$. All $R_i$ with $i\ge n$ are polynomial multiples of $R_n$.

Discard also the even classes with $s(a)-j<5K/16$. In the uniform distribution of residues, $j=h$, for $1\le h<K$, has probability $2^{-h-1}$. The bottom $h+1$ bits of $a$ then contain $h-1$ ones and the top $K-h-1$ bits are free. Thus

$$
\mathbb E[\mathbf1_{a\ {\rm even},\,j<K}\,2^{j-s(a)}]
=\sum_{h=1}^{K-1}2^{-h}\,(3/4)^{K-h-1}
\le\tfrac83(3/4)^K.
$$

Markov's inequality bounds the second discard by $(8/3)2^{-(\log_2(4/3)-5/16)K}$. The exponent exceeds $1/10$ since $3^{80}<2^{127}$.

Let $P$ be a reduced prefix with indices $i<m$. The terms omitted from $P$ and their first derivatives are divisible by $2^{K+H}$ everywhere. Indeed they retain at least $\lfloor i/2\rfloor-2$ even factors for $i\ge m$. On any retained class where $P$ extends to a witness with derivative valuation $\lambda\le H$, we therefore have $v(P'(x))=\lambda$ and $v(P(x))\ge K+H$, since $G-j\ge K+H$. Integral Taylor expansion from $x$ to $a$ now gives $v(P'(a))=\lambda$ and $v(P(a))\ge K+\lambda$. This last, stronger precision is needed. Call any retained residue class satisfying these two conditions for some $\lambda\le H$ eligible for $P$. Strong Hensel lifting provides a root congruent to $a$ **modulo $2^K$**, as $K>\lambda$. The case $P(a)=0$ uses $a$ itself. The polynomial is nonzero since $P(0)>0$, so it accounts for at most $m$ eligible residues. If $W_a$ counts eligible prefixes at $a$, then $\sum_a W_a\le m2^{m-2}$.

Each eligible prefix has $2^{n-m}$ completions to length $n$, counting the indices below $n$. For each completed polynomial $Q$, $v(Q'(y))=\lambda$ throughout the class of $a$. Its tail derivatives vanish at the required precision. The integer Taylor expansion implies $v(Q(y)-Q(z))=\lambda+v(y-z)$ for distinct points in that class. Hence the points with $v(Q(y))\ge t'$ occupy at most one ball of mass $2^{\lambda-t'}$. Every witness extending $Q$ lies in this ball by the bound on $R_n$. Summing over eligible prefixes and completions bounds the retained mass by

$$
\sum_a W_a\,2^{n-m}\,2^{H-t'}
\le 2^{1-m+H-5K/16}\sum_aW_a
\le m2^{-7K/64}.
$$

The three probability bounds total $O(2^{-K/10})=O(G^{-1/10})$. This proof treats all even classes, including the deep classes tending to $-2$.
