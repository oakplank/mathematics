# How often can the factorial excess be small?

Jacob Branch (@oakplank), with proof development and checks by Codex. Research preprint.

Let $g(n)$ be the maximum of $a+b-n$ over positive integers $a,b$ with $a!b!\mid n!$. Write $E(X,r)$ for the number of integers $X<n\le 2X$ with $g(n)<r$. All logarithms are natural unless a base is shown.

**Theorem 1.** If $r=r(X)$ is a positive integer and $r=o(\log X/\log\log X)$, then $E(X,r)\le X^{o(1)}$. More precisely, for all sufficiently large integer $X$ and $(\log X)^{1/3}\le r\le\log X$,

$$E(X,r)\le \exp(C r\log\log X)$$

with an absolute constant $C$. Thus below this scale even $X^{0.01}$ eventually exceeds the number of exceptions. The cutoff for this last assertion depends on the function $r(X)$.

**Theorem 2.** Fix $0<c<1$ and take $r=\lfloor c\log_2 X\rfloor$. The number of inputs in $(X,2X]$ where some *single prime* makes the desired factorial split impossible is $X^{c+o(1)}$. In particular $E(X,r)\ge X^{c+o(1)}$, in the sense that its lower logarithmic exponent is at least $c$. Formula (5) gives its binary contribution up to an additive $O(r^2)$.

The first result controls failures of a common split at every prime. The second counts the part forced by one prime at the larger, logarithmic scale. Li's Theorem 1.1 gives a lower bound of order $\log X$ outside $o(X)$ inputs. Theorem 1 gives a smaller exceptional set at a smaller scale. Li's Question 9.5 asks for effective power savings at his logarithmic coefficient. That question remains open here. [Li, Theorem 1.1 and Question 9.5](https://arxiv.org/html/2606.23661v2) · [Earlier fixed-threshold proof](fixed-excess.md)

## Choosing a common factorial pair

Put $m=n+r$, $W=(n+1)\cdots(n+r)$. A split $a+b=m$ works exactly when $W\mid\binom ma$. A larger excess can always be reduced to $r$ by decreasing one or both positive arguments.

Write $L=\log X$, $H=\log L$. First assume $L^{1/3}\le r\le L$. Set

$$h_p=v_p(W(m+1)),\quad Q=\prod_{p\le r}p^{h_p}\prod_{r<p\le 2r}p.$$

Use $a=Qt-1$ in $1\le a<m$. The permitted integers $t$ form an interval of length $U=m/Q+O(1)$. For $p\le r$ and $v_p(m+1)<j\le h_p$, the residue of $a$ modulo $p^j$ exceeds that of $m$. Kummer's theorem gives at least $h_p-v_p(m+1)=v_p(W)$ borrows. For $p>r$ dividing $W$, only one term $m-i$, $0\le i<r$, is divisible by $p$. It suffices to have $a\bmod p\ge r$. Indeed, at every level through $v_p(m-i)$ the residue of $m$ is $i$, while that of $a$ is at least $r$. For $r<p\le 2r$ the choice of $Q$ ensures this.

For $p>2r$ dividing $W$ remove the $r$ classes of $t$ for which $Qt-1\bmod p<r$. The step $Q$ is invertible at every such prime. We prove that some $t$ remains whenever

$$U\ge\exp(C_1rH). \tag{1}$$

Set $Y=L^5$ and let $\mathcal P$ contain the primes of $W$ in $(2r,Y]$. Put $S=\sum_{p\in\mathcal P}r/p$ and $V=\prod_{p\in\mathcal P}(1-r/p)$. The classical reciprocal-prime estimate $\sum_{p\le z}1/p=\log\log z+O(1)$ gives $S=O(r)$ because $\log Y/\log(2r)\le15$. Since $r/p<1/2$, we have $V\ge e^{-2S}$.

On any interval containing $T$ terms, with any progression step coprime to all $p\in\mathcal P$, the number avoiding the small-prime classes is between

$$\tfrac34 TV-D\quad\hbox{and}\quad\tfrac54 TV+D,\qquad
D=\exp(C_2rH). \tag{2}$$

Here is a direct proof. Use two adjacent Bonferroni truncations at $J$ and $J+1$, with $J=\lceil 20(S+1)\rceil$. Their normalized main terms enclose $V$ and differ by at most $S^{J+1}/(J+1)!\le V/4$. In counting each intersection, each joint residue class costs at most one rounding error by the Chinese remainder theorem. Both total errors are at most $\sum_{j\le J+1}\binom{\#\mathcal P}{j}r^j\le(1+rY)^{J+2}\le D$. This proves (2) uniformly in the interval and in the allowed progressions. [Bonferroni sieve inequalities](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)

For a prime $p>Y$ of $W$, apply the upper bound in (2) separately to each of its $r$ forbidden classes. Inside one such class there are at most $U/p+1$ terms, with step $p$ in $t$. Write $w$ for the number of these primes. We have $w\le\log W/\log 2=O(rL)$ and $\sum_{p>Y,\ p\mid W}r/p\le rw/Y=o(1)$. Subtracting all their possible contributions from the lower bound in (2) leaves at least

$$\tfrac34 UV-\tfrac54 UV\,rw/Y-O((1+rw)(D+1)).$$

This is positive under (1), for a sufficiently large absolute $C_1$. Using the small-prime estimate also *inside* a large-prime class retains the factor $V$ in the subtracted term.

## Counting inputs with a short progression

For each $p\le r$, choose an index $i_p\in[1,r+1]$ where $e_p=v_p(n+i_p)$ is maximal. For $j\ne i_p$, $v_p(n+j)\le v_p(j-i_p)$. Therefore

$$h_p-e_p\le v_p((i_p-1)!(r+1-i_p)!)\le v_p(r!).$$

Let $A=\prod_{p\le r}p^{e_p}$. Then $Q\le A\,r!\,(2r)^{2r}\le A\exp(O(rH))$. If no split works, (1) implies $A\ge X\exp(-O(rH))$. The assignments of all $i_p,e_p$ number at most $((r+1)(1+\log_2(3X)))^r=\exp(O(rH))$. For a fixed assignment, the integers $n$ lie in one class modulo $A$, hence there are at most $X/A+1=\exp(O(rH))$ of them. Summing proves the explicit bound in Theorem 1. For smaller $r$, enlarge it to $\lceil L^{1/3}\rceil$ and use monotonicity of $E(X,r)$.

## Counting individual prime obstructions

Farhi's least-common-multiple identity for a row of Pascal's triangle gives the exact test for whether some split passes a *specified* prime $p$:

$$p^{v_p(W(m+1))}\le m+1. \tag{3}$$

If $p\mid W$, the row endpoints have valuation zero and cannot introduce fictitious passing splits. If $p\nmid W$, every split passes that prime. [Farhi's identity](https://arxiv.org/abs/0906.2295)

Suppose $X>r2^r$. For $p>r$ at most one of the $r+1$ factors is divisible by $p$, and its prime power is at most $m+1$. Hence a failing prime must satisfy $p\le r$. Its maximizing power $p^{e_p}$ must exceed $r$, since $p^{h_p-e_p}\le p^{v_p(r!)}\le 2^r$. The latter bound follows from $v_p(r!)\le r/(p-1)$ and $p^{1/(p-1)}\le2$. The maximizing index $i$ is then unique and

$$h_p=e_p+b_{p,i},\qquad b_{p,i}=v_p((i-1)!(r+1-i)!).$$

Writing $n+i=u p^{e_p}$, test (3) fails exactly when $u<p^{b_{p,i}}$. Indeed $m+1=n+i+(r+1-i)$ and the final offset is smaller than $p^{e_p}$. Conversely, a candidate $n=u p^e-i$ in the target interval, with $p\nmid u$ and $u<p^{b_{p,i}}$, has $p^e>r$ under the same assumption on $X$. This proves the exact formula as a union of integer families:

$$ n=u p^e-i,\quad 1\le i\le r+1,\quad p\le r,\quad p\nmid u,\quad 1\le u<p^{b_{p,i}}. \tag{4}$$

For $p=2$ and each permitted odd $u$, the interval $(X,2X]$ contains exactly one $u2^e$ since $u<X$. Translating the interval by $i$ changes the count over the union of cofactors by at most $2i$ for this index. Different odd cofactors cannot coincide at that index, and different indices of a binary failure cannot coincide in the translated count by uniqueness. When $r\ge3$ each $b_{2,i}\ge1$. Legendre's formula therefore gives the number $B(X,r)$ failing the binary test as

$$B(X,r)=2^{r-1}\sum_{j=0}^r2^{-s_2(j)-s_2(r-j)}+O(r^2), \tag{5}$$

where $s_2$ counts the ones in binary. Each odd-prime family contributes at most one integer, since the shifted interval $(X+i,2X+i]$ has endpoint ratio less than two. The number of such families is at most $r(r+1)3^{r/2}$ since $p^{1/(p-1)}$ decreases for $p\ge3$. Thus (5) counts the union of failures at all primes with an additional error between zero and $r(r+1)3^{r/2}$.

There is a short recursion for the factor multiplying $2^{r-1}$ in (5). Denote that sum by $F(r)$ and put $F(-1)=0$, $F(0)=1$. Splitting $j$ by parity and using $s_2(2j)=s_2(j)$ and $s_2(2j+1)=1+s_2(j)$ gives

$$F(2k)=F(k)+\tfrac14 F(k-1),\qquad F(2k+1)=F(k).$$

In particular $F(r)\ge1$ for every $r$. One has $F(2^k-1)=1$ and $F(2^k)=1+k/4$ for $k\ge0$. The binary main term is therefore at least $2^{r-1}$, and the elementary bound $F(r)\le r+1$ suffices for the upper estimate. With $r=\lfloor c\log_2 X\rfloor$ one has $X>r2^r$ for large $X$. The binary main term is $X^{c+o(1)}$ and the other errors are smaller. This proves Theorem 2.

**Finite checks.** Direct factorial division across 2,004 rows found 108 cases where each prime passed individually but no common split worked. It verified all 6,113 candidate pairs produced by the progression test on the same rows. At $r=12$ on $(66013,132026]$, direct valuation counts and (4) agree at all primes. Exactly 3,328 inputs fail at two and 3,984 fail at some prime. These checks test the finite identities and the construction. The growth rates follow from the proof. [Run the checks](check_growing_excess.py)

As an external comparison, the published table has 66 inputs with $g(n)<6$ in $(4096,8192]$. All 66 have a single-prime obstruction. At threshold 9 in $(17011,34022]$, the table has 547 exceptions. Formula (4) accounts for 504. The remaining 43 illustrate the common-split issue. [Pinned numerical table](https://github.com/peter-rich/erdos-problem-400-numerics/blob/2690d205c411f85c797e9f82505f232109dc5757/g2%20values.csv)
