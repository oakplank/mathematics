# The integers with small factorial excess in Erdős Problem 400

Jacob Branch (@oakplank), with proof development and checks by Codex. Research preprint, 29 November 2026.

Write $g_2(n)$ for the largest $a+b-n$ with $a,b$ positive integers and $a!b!\mid n!$. Fix an integer $r\ge2$. This note describes all sufficiently large $n$ for which $g_2(n)<r$. For example, at $r=2$ they are exactly $2^j-1$ and $2^j-3$. Their count through $X$ is $2\log_2 X+O(1)$. The threshold beyond which the classification holds can depend on $r$.

**The fixed-excess theorem.** Put $m=n+r$. For all sufficiently large $n$,

$$g_2(n)\ge r\quad\Longleftrightarrow\quad
 (n+1)(n+2)\cdots(n+r+1)\mid\operatorname{lcm}(1,2,\ldots,m+1). \tag{1}$$

Equivalently, up to a finite set of inputs, the exceptions are the following explicit families. For each prime $p\le r$ and $1\le i\le r+1$ set

$$b_{p,i}=v_p((i-1)!(r+1-i)!).$$

Include the numbers $u p^j-i$ for every $1\le u<p^{b_{p,i}}$ with $p\nmid u$, as $j$ runs through the positive integers. Write $N_{p,i}$ for the number of these choices of $u$. Then

$$\#\{n\le X:g_2(n)<r\}=
\left(\sum_{p\le r}\frac{\sum_{i=1}^{r+1}N_{p,i}}{\log p}\right)\log X+O_r(1). \tag{2}$$

Here $v_p$ counts the factors of $p$ and $\log$ is the natural logarithm. The constants and exception threshold in (1) are for a fixed $r$. The question about $r$ proportional to $\log n$ remains open. Li proves a density-one estimate on that scale. Farhi's identity for the least common multiple of a row of Pascal's triangle gives the necessary direction in (1). Our argument proves sufficiency at all sufficiently large inputs. [Erdős #400](https://www.erdosproblems.com/400) · [Li, Theorem 1.1](https://arxiv.org/html/2606.23661v2#S1.SS1) · [Farhi, 2009](https://arxiv.org/abs/0906.2295)

## One prime at a time

An excess of at least $r$ permits an excess of exactly $r$. Decrease the arguments one unit at a time, keeping them positive. Each new factorial product divides the preceding one. For $a+b=m$, define $W=(n+1)\cdots(n+r)$. The desired condition is $W\mid\binom ma$. Farhi's identity says that the least common multiple of the entire row is $\operatorname{lcm}(1,\ldots,m+1)/(m+1)$. This proves necessity in (1).

For a prime $p$ set

$$H_p=v_p(W),\quad t_p=v_p(m+1),\quad
h_p=H_p+t_p,\quad e_p=\max_{1\le i\le r+1}v_p(n+i),\quad q_p=p^{h_p}.$$

Condition (1) on the right means precisely $q_p\le m+1$ for every $p$. A prime $p>r$ divides at most one of the $r+1$ terms, so this inequality always holds at those primes. For $p\le r$ choose an index $i$ achieving $e_p$. For any other $j$, $v_p(n+j)\le v_p(i-j)$ since $v_p(n+i)\ge v_p(n+j)$. Consequently $0\le h_p-e_p\le b_{p,i}$, bounded in terms of $r$ alone.

Fix $C$ so $2^C>r+1$. For each $p\le r$ impose

$$ a\equiv-1\bmod p^C,\qquad
 a\bmod q_p\ \in [q_p-p^{e_p},\,q_p). \tag{3}$$

The second constraint occupies at least a fixed positive fraction of a period. We claim that (3) gives $v_p\binom ma\ge H_p$ whenever $0<a<m$. Subtracting $a$ from $m$ in base $p$ borrows at level $l$ when $a\bmod p^l>m\bmod p^l$. Kummer's theorem counts these levels. We get a borrow for every $t_p<l\le h_p$. For $l\le C$, the low digits of $a$ are all $p-1$, while $m\bmod p^l<p^l-1$ for $l>t_p$. For $C<l\le e_p$, the maximizing term either is $m+1$, in which case $t_p=e_p$, or is $m-j$ for $0\le j<r$. In the latter case $m\bmod p^l=j<p^C-1\le a\bmod p^l$. For $l>e_p$ the digits of $a$ in positions $e_p,\ldots,h_p-1$ are all $p-1$. If $e_p>t_p$, the strict low-digit comparison at $e_p$ therefore persists. If $e_p=t_p$, the digit of $m$ in position $e_p$ is smaller than $p-1$, which gives the comparison from that position on. This also covers $e_p=0$. Thus there are at least $h_p-t_p=H_p$ borrows.

For $p>r$ dividing $W$, require $a\bmod p\notin\{0,\ldots,r-1\}$. If $p^d\mid m-j$ with $0\le j<r$, then $m\bmod p^l=j$ for $1\le l\le d$. The restriction on $a$ gives a borrow at all these levels. Such $p$ divides only this term of $W$. Primes outside $W$ require no test.

## The small primes can use the same interval

Suppose infinitely many targets pass every local test $q_p\le m+1$ and have no common choice of $a$. Take a subsequence on which every ratio $\log q_p/\log n$ for $p\le r$ tends to a limit $\rho_p\in[0,1]$. These limits satisfy

$$\sum_{p\le r}\rho_p\le1. \tag{4}$$

To prove (4), hold each maximizing index $i_p$ fixed by passing to a subsequence. Apply the rational $S$-adic Subspace Theorem in dimension two. At infinity take forms $(x,y)$. At each $p\le r$ use $(x+i_p y,y)$. Each pair is linearly independent. For the primitive vector $(n,1)$ the product of their absolute values is $n/\prod_{p\le r}p^{e_p}$. If this product were less than $n^{-\epsilon}$ infinitely often for any fixed $\epsilon>0$, the theorem would put infinitely many such vectors on one fixed rational line. Each line contains at most one of them. Thus $\prod p^{e_p}\le n^{1+\epsilon}$ eventually. As $h_p-e_p$ is bounded this proves (4). The same argument bounds the product for arbitrary targets, independently of the local tests. [Evertse, Theorem 1.1](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf)

Call a prime large in this paragraph if $\rho_p>0$, and let $s$ be the number of these primes. If $s=0$ use the entire interval $[m/4,m/2]$. If $s=1$ use the middle half of the band $[q_p-p^{e_p},q_p)$ at this one prime. It has length $\gg_r q_p$, a positive power of $n$ along the subsequence. Since $q_p\le m+1$, it lies inside $(0,m)$ for large $n$.

Suppose $s\ge2$. Put $V=\lfloor\min_{\rho_p>0}p^{e_p}/10\rfloor$. This is at least $n^\delta$ for some $\delta>0$ along the subsequence. Partition each residue interval $[0,q_p)$ for these primes into $\lceil q_p/V\rceil$ intervals of length at most $V$. There are $K=\prod_{\rho_p>0}\lceil q_p/V\rceil$ joint boxes. Put the $K+1$ integers $8kV$, $0\le k\le K$, into these boxes using their residues. Two land in one box. Their positive difference $T$ lies within $V$ of a multiple of every $q_p$ in the product. Therefore every integer in $[T-4V,T-3V]$ is between $2V$ and $5V$ below such a multiple and satisfies each of the required bands in (3). The lower endpoint is positive since $T\ge8V$. For the upper endpoint we have

$$ T\le 8VK\ll_r\frac{\prod_{\rho_p>0}q_p}{V^{s-1}}\le n^{1+o(1)}/V^{s-1}<m$$

for large $n$, by (4). This gives a whole interval of length $V$ for the high digits of all the large primes.

In all cases we have an interval in $(0,m)$ of length at least $n^\delta$, for some fixed $\delta>0$ along the subsequence. It meets the band condition throughout for every positive-scale prime. Take $a\equiv-1$ modulo the least common multiple of all the fixed $p^C$ and all zero-scale $q_p$. This modulus is $n^{o(1)}$ and forces (3) at the remaining small primes. The interval contains an arithmetic progression of $U\ge n^{\delta/2}$ such integers for all large $n$. Its step has no prime factors above $r$.

## Removing the other prime factors

Let $\mathcal P$ be the primes $p>r$ dividing $W$ and let $w=|\mathcal P|$. Since $W=O_r(n^r)$ and a product of $w$ distinct primes is at least $w!$, we have $w=O_r(\log n/\log\log n)$. On the progression, each such $p$ forbids $r$ residue classes. Inclusion-exclusion and the Chinese remainder theorem give the number of surviving choices as

$$U\prod_{p\in\mathcal P}(1-r/p)+O((1+r)^w).$$

For a subset of $s$ primes there are $r^s$ excluded joint residue classes, each counted with rounding error at most one. This gives the displayed error on summing. Every factor of the product is at least $1/(r+1)$, so the main term is at least $U(r+1)^{-w}$. It exceeds the error for all sufficiently large $n$ along the subsequence. A surviving $a$ works at every prime. This contradicts the choice of the subsequence and proves (1).

## The exceptional inputs and their count

For a failing $p\le r$, $q_p>m+1$ forces $e_p\to\infty$ along unbounded failing targets. As soon as $p^{e_p}>r$, the maximizing index $i$ is unique and $v_p(n+j)=v_p(|i-j|)$ for $j\ne i$. Write $n+i=u p^{e_p}$ with $p\nmid u$. Then $h_p=e_p+b_{p,i}$ and the failure condition becomes

$$p^{e_p+b_{p,i}}>u p^{e_p}+(r+1-i).$$

This is equivalent to $u<p^{b_{p,i}}$ since $0\le r+1-i<p^{e_p}$. This proves the family description in both directions. In one base, distinct families intersect only finitely often by the uniqueness of the large prime power's index and of its prime-free cofactor. For different bases, an unbounded intersection would have $\rho_p=\rho_q=1$, contrary to (4), whose proof applies to all targets. Each family therefore contributes $\log X/\log p+O_r(1)$, and (2) follows.

At $r=2$, only $p=2$ occurs and only $i=1,3$ give $b_{2,i}=1$. This gives $2^j-1$ and $2^j-3$. The [elementary proof for this threshold](g2-one.md) avoids the Subspace Theorem. For example $n=19$ obeys the local divisibility criterion for $r=2$, yet no factorial pair reaches excess two. This is why the theorem states an eventual equivalence. The [finite check](check_fixed_excess.py) tests the two directions separately.

Scott Carnahan identified the family $2^j-1$ in 2013. He also computed large values at powers of two. The classification distinguishes the two sides of each large power. For any fixed $d\ge0$,

$$g_2(2^j+d)\longrightarrow\infty.$$

For every fixed $d\ge3$ the opposite side satisfies $g_2(2^j-d)=d-2$ for all sufficiently large $j$. The eventual values for $d=1,2$ are one and two, respectively. To verify these assertions, consider any one exceptional family $u p^e-i$ at a fixed threshold. It can agree with $2^j+s$ infinitely often only for $p=2$, $u=1$, $i=-s$. For an odd $p$, apply the same two-dimensional Subspace Theorem argument as (4), using shifts $n-s$ at two and $n+i$ at $p$. Their prime-power parts would both be comparable to $n$. For $p=2$ and unequal shifts use that a nonzero fixed integer cannot be divisible by arbitrarily large powers of two. Equal shifts then force $u=1$ since $u$ is odd. For $s=-d$, $d\ge3$, the family at $i=d$ is absent at $r=d-2$ and present at $r=d-1$, as $v_2((d-1)!)>0$. At $d=3$ use $g_2(n)\ge1$ directly for the lower bound. The cases $d=1,2$ follow from the lists for $r=2,3$. [Carnahan's observations and data](https://mathoverflow.net/questions/137920/how-ab-can-grow-when-ab-mid-n/138124#138124)

The [multiplicity estimate](fixed-excess-multiplicity.md) shows that every sufficiently large passing input has at least a constant times $n/(\log\log n)^r$ ordered pairs realizing excess $r$. The constant depends on $r$.
