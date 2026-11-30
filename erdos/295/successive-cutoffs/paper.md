# Step frequencies for shortest Egyptian fraction expansions

Jacob Branch (@oakplank) · Research preprint · 30 November 2026

For Erdős problem 295, let $k(n)$ be the shortest length of a sum of distinct positive unit fractions equal to one with every denominator at least $n$. Put $\Delta(n)=k(n+1)-k(n)$. Then the natural densities of the individual step sizes exist and are
$$
  d\{\Delta=1\}=3-e,\qquad d\{\Delta=2\}=e-2,\qquad
  d\{\Delta\notin\{1,2\}\}=0.
$$
In particular the least integer that bounds the increase on a density-one set is two. The proportions are about 28.17% and 71.83%. They describe the limit as the number of cutoffs examined tends to infinity. An individual cutoff can behave differently.

We also prove $k(n+3)-k(n)\ge4$ on a set of natural density one. Thus three consecutive increases of one have density zero. Erdős's question about whether $k(n)-(e-1)n$ tends to infinity remains open. [Erdős Problem 295](https://www.erdosproblems.com/295)

The proof needs both inequalities. The forward construction replaces one term by three to give $\Delta\le2$ almost everywhere. The reverse construction below replaces two terms by one to give $\Delta\ge1$ almost everywhere. A separate quantitative estimate rules out a contribution to the mean from a sparse set of large jumps.

## A shortest list fills its interior up to $O(\log\log n)$ holes

Fix $1<a<b<e$. For every sufficiently large cutoff $v$, every shortest list $A$ at $v$ omits at most $O_{a,b}(\log\log v)$ integers in $[av,bv]$. More generally the bound is $O_{a,b}(1+\ell+\log\log v)$ for a list of length $k(v)+\ell$, $0\le\ell\le\log v$.

Let $h(v)$ be the first number of consecutive allowed denominators whose reciprocals sum to at least one. Their endpoint $J=v+h(v)-1=ev+O(1)$ by integral comparison. This block maximizes the sum at its length. Its prefix through $J-1$ leaves a positive deficit at most $1/J$, with denominator dividing $\operatorname{lcm}(1,\ldots,J-1)=\exp(O(v))$. OpenAI's short-fraction theorem expands a positive proper rational of denominator $b$ into $O(1+\log\log(3b))$ distinct unit fractions. Each denominator in the expansion of this deficit is at least $J$ by positivity. Thus $h(v)\le k(v)\le h(v)+O(\log v)$, by the Erdős–Straus prefix construction. [Original Monthly solution](https://doi.org/10.2307/2317539) · [Short Egyptian fractions, Theorem 1.1](https://github.com/openai/math/tree/main/preprints/Short-Egyptian-fractions-September-25-2026)

Write $j=v+|A|-1=ev+O(\log v)$. Pair each hole in $[v,j]$ with an inserted denominator above $j$. Each pair incurs nonnegative loss. The sum of all losses is $O((\log v)/v)$, since the crossing at $J$ overshoots by at most $1/J$ and there are $O(\log v)$ further terms. For a hole $h\le bv$, its loss is at least $1/h-1/j\gg_b 1/v$. Thus the number $s$ of holes in the indicated interval is $O(\log v)$. Likewise each inserted term above $cv$ costs at least $1/j-1/(cv)\gg_c 1/v$ for fixed $c>e$. There are $O_c(\log v)$ such entries, with no bound on their maximum. [Harmonic loss identity, §1](https://github.com/tienxion/ai-erdos/blob/f617fef443d3cdd94d23243f664d4c3b4d990881/erdos295_reviewed_lower_bounds.pdf)

Choose $b<p<q<e$. Insert all $s$ omitted terms. The inserted mass $S$ satisfies $s/(bv)\le S\le s/(av)$. Delete old terms in $[pv,qv]$ until their total $T$ first reaches $S$. If $s=0$, there is nothing to prove. The coarse bound leaves $\gg v$ available old terms, more than enough. The number $m$ deleted satisfies
$$
                    (p/b)s\le m\le(q/a)s+1.
$$
The first inequality uses $T\le m/(pv)$. For the second, the first $m-1$ terms have total less than $S$ and each has size at least $1/(qv)$. The remaining deficit $R=T-S$ lies in $[0,1/(pv))$. Its reduced denominator $b_R$, with denominator one for zero, is at most $(qv)^{m+s}$. Only edited terms enter this bound.

Complete $R$ above the original cutoff, permitting the completion to change some old terms. The completion lemma gives a cost of $O(1+\log(2+\log(b_Rv)))$ terms whenever $R\le2/v$ and the partial list has at most $3v$ terms. Both conditions hold. Since $m+s=O(\log v)$, this cost is $O(\log\log v)$.

Here is the completion argument. First subtract at most 48 free terms from $(16v,24v]$ until the deficit is below $1/(16v)$. While the deficit is at least this threshold, each subtraction is positive, stays below the deficit and removes at least $1/(24v)$. More than $3v+48$ positions are available there for large $v$. For $P\in[8v,16v]$, an old denominator $d$ contributes at most $1+\log2$ in all to the quantities $\sum_{P\mid d} P/d$, since the complementary divisors $d/P$ are distinct integers within a factor of two. After these additions there are at most $4v$ old entries and $4v(1+\log2)<8v$. Some scale therefore has old normalized reciprocal mass below one. Expand the remaining deficit times $P$ by the short-fraction theorem, omitting this step for zero. Its denominator divides $b_R$ times at most 48 integers of size at most $24v$. Combine the result with the old multiples divided by $P$, at total mass less than two. Replace two copies of an even denominator $d$ by one at $d/2$, and two copies of odd $d\ge3$ by $(d+1)/2$ and $d(d+1)/2$. The length falls or the sorted tuple decreases lexicographically at fixed length, so this terminates. Duplicate ones cannot occur. Scale back by $P$. All rewritten terms are multiples of $P$, hence disjoint from the old nonmultiples, and their denominators are at least $v$. This proves the claimed cost. [Takenouchi's duplicate removal, Appendix A.1](https://arxiv.org/html/2611.33241v1#A1)

The competitor has length at most $|A|-(p/b-1)s+O(\log\log v)$, and every competitor has length at least $k(v)=|A|-\ell$. Rearranging proves the interior estimate. The end of the interval must be bounded away from $ev$ in this argument.

## Merging two old terms at the preceding cutoff

Write $\theta=\log3-1>0$. Fix $1<\rho\le8/7$. For any fixed $0<\gamma<\theta$, almost every $n$ has at least $(\log n)^\gamma$ distinct reduced ratios $R=v/u\in(1,\rho]$ with $(u,v)=1$ and $uv\mid n$. Raouj, Stef and Tenenbaum prove the limiting distribution for the count with $|\log(v/u)|\le(\log n)^\alpha$. Take $1-\log3<\alpha<0$ with $\theta+\alpha>\gamma$, discard the equal pair and divide by two for orientations. [Raouj, Stef and Tenenbaum, Theorem 1.1](https://tenenb.perso.math.cnrs.fr/PPP/RST.pdf)

For each such ratio take the two integers
$$
                    x=n(1+1/R),\qquad y=n(1+R).
$$
They satisfy $x<2n<y$ and $1/x+1/y=1/n$. Distinct ratios give pairwise disjoint pairs, since each coordinate is injective and their ranges do not overlap. All terms lie in $[15n/8,15n/7]$. For large $n$, this lies inside $[(9/5)(n+1),(11/5)(n+1)]$. The interior estimate applied at $n+1$ shows that at most $O(\log\log n)$ pairs meet a hole in any shortest list there. A surviving pair can be deleted and replaced with $1/n$, which was absent. This gives a list at cutoff $n$ with one fewer term and proves $\Delta(n)\ge1$ on a density-one set.

## Splitting one old term at the succeeding cutoff

For fixed $c>e$ and $D>1$, a shortest list has $O_{c,D}(\log\log n)$ occupied positions in $[cn,n^D]$. To see this, remove the $r=O_c(\log n)$ entries there and fix $e<p<q<c$. Insert free terms from $[pn,qn]$ in order until the next one would overshoot the removed mass, or stop at equality. This interval has $\gg n$ free positions by the coarse estimate. Each inserted term supplies at least $1/(qn)$ and the removed mass is at most $r/(cn)$, so at most $(q/c)r$ insertions are needed before the stop. The residual is smaller than $1/(pn)$; its denominator is at most $(n^D qn)^{O(1+r)}$. The completion lemma fills it in $O(\log\log n)$ terms. Minimality gives $(1-q/c)r=O(\log\log n)$.

Fix a coprime seed $a<b$ with $1<B=b/a\le\rho=8/7$ and restrict to multiples $n=abm$. On relative density one of these multiples, the close-divisor theorem applied to $m$ supplies at least $(\log m)^\gamma$ distinct ratios $R=v/u\in(1,\rho]$ with $uv\mid m$. Discard $R=B$. The weights $w_1=au,w_2=bu,w_3=av$ are distinct divisors of $n$. With $S=w_1+w_2+w_3$, the three integers $nS/w_i$ have reciprocals summing to $1/n$. Divided by $n$, the denominators are $1+B+R,\ (1+B+R)/B,\ 1+(1+B)/R$. Each coordinate is injective in $R$ and all three belong to $[11/4,23/7]$. Thus a retained denominator blocks at most three candidate triples, and only $O(\log\log n)$ retained terms lie in that band. There are enough free triples to replace $1/n$ while keeping all other terms. If $n$ is absent, the old list already meets the new cutoff. For $0<\sigma<\gamma$ there are also at least $(\log n)^\sigma$ **pairwise disjoint** free triples for large $n$ on these multiples. Any triple meets at most six other triples by coordinate injectivity.

The union of all seed progressions has density one, by the same close-divisor theorem applied to $n$. Davenport and Erdős proved that the lower natural density of a set of multiples is the limit of the densities of its finite subunions. Given any $\delta>0$, finitely many seed progressions therefore cover lower density at least $1-\delta$. Only a density-zero subset of these finitely many progressions fails the construction. Let $\delta$ tend to zero. This proves $\Delta(n)\le2$ almost everywhere and gives the stated disjoint choices for any fixed $\sigma<\theta$. Intersect with the reverse result to get $\Delta(n)\in\{1,2\}$ almost everywhere. [Davenport and Erdős, Theorem 1(b)](https://www.renyi.hu/~p_erdos/1936-04.pdf)

## Recovering the frequencies

The mean increment tends to $e-1$ by telescoping $k(\lfloor X\rfloor+1)-k(1)$. A density-zero exceptional set alone permits rare jumps to carry positive mean. Here is a short proof that it does not. At every large cutoff, the completion lemma gives $\Delta(n)\ll1+\log\log(3n)$. If $n$ occurs, remove it. The deficit $1/n$ is at most $2/(n+1)$, so the completion lemma applies at $v=n+1$ with reduced deficit denominator $n$. If $n$ is absent the list already meets the new cutoff.

For the tail count, choose a prime $p\mid n$, and put $m=n/p$. For every $d\mid m^2$ with $d\le m$, split $1/n$ at denominators $x=n+d$ and $y=n+n^2/d$. Then split $1/x$ at $3x,4x,5x,6x,20x$, as $20+15+12+10+3=60$. All six denominators are at least $3n$. Since $y/x=n/d$, at most five values of $d$ cause an internal collision. Each of the six coordinates is injective in $d$, so the $O(\log n)$ large old entries block only $O(\log n)$ more choices. Pairing divisors about $m$ gives at least $3^{\omega(n)-1}/2$ choices, where $\omega(n)$ counts the distinct prime factors of $n$. Thus $\Delta(n)\le5$ whenever $\omega(n)\ge a\log\log n+B$, for $a=1/\log3<1$ and a suitable constant $B$.

For completeness, $\sum_{n\le X}a^{\omega(n)}\ll X(\log X)^{a-1}$. Put $f(n)=a^{\omega(n)}$. In $\sum f(n)\log n$, expand $\log n$ over the exact factors $p^j\Vert n$. Use multiplicativity and then drop the coprimality condition and bound $f(p^j)\le1$. Since $\sum_{p^j\le Y}j\log p\ll Y$ by Chebyshev's estimate, this gives $O(X\sum_{m\le X} f(m)/m)$. The Euler product and Mertens' estimate bound the latter sum over $m$ by $O((\log X)^a)$. Divide by $\tfrac12\log X$ on $n>\sqrt X$, and count the other terms trivially. Every $n\le X$ below the prime-factor threshold contributes at least $a^{a\log\log X+B}$. So the number of possible exceptions to $\Delta\le5$ is $O(X/(\log X)^\eta)$, where $\eta=1-a+a\log a>0$.

The total increase from jumps above five is $o(X)$ by the general bound and the exceptional count. Jumps of three through five also contribute $o(X)$, since their union has density zero. Zeros have density zero by the reverse construction. Consequently, with $A_i(X)=\#\{n\le X:\Delta(n)=i\}$,
$$
        A_1(X)+A_2(X)=X+o(X),\qquad
        A_1(X)+2A_2(X)=(e-1)X+o(X).
$$
Subtracting gives the two asserted frequencies.

**Exact-start convention.** OEIS A192881 requires the denominator $n$ itself to occur. If $\Delta(n)>0$, every shortest list at cutoff $n$ contains $n$. Otherwise that same list would show $k(n+1)\le k(n)$. Thus the OEIS sequence agrees with $k(n)$ on a set of density one. Intersect that set with its shift by one. The successive differences of the OEIS sequence have the same two limiting frequencies, without assuming that the conventions agree at all indices. [OEIS A192881](https://oeis.org/A192881)

## Three-step changes

Write $k(n)$ for the fewest distinct unit fractions that sum to one with all denominators at least $n$. Put $\Delta(n)=k(n+1)-k(n)$. Then
$$
                  k(n+3)-k(n)\ \ge 4
                     \qquad\text{for almost every } n.                    \tag{1}
$$
Here and below, “almost every” means that the excluded integers have natural density zero. Thus $111$, three consecutive increments of one, has density zero. If $A_{ij}(X)$ counts starts $n\le X$ with $(\Delta(n),\Delta(n+1))=(i,j)$, the earlier one-step law gives
$$
\begin{split}
 0\ \le\ &\liminf A_{11}(X)/X\ \le\ \limsup A_{11}(X)/X
                    \ \le\ (3-e)/2=0.140859\ldots,\\
 &A_{12}(X)=A_{21}(X)+o(X)=(3-e)X-A_{11}(X)+o(X),\\
 &A_{22}(X)=(2e-5)X+A_{11}(X)+o(X).
\end{split}                                                            \tag{2}
$$
In particular both directions of change between step sizes occur with lower density at least $(3-e)/2$. The existence or positive lower density of $11$ remains open.

The change of cutoff in (1) uses
$$
 \frac{3}{2n}+\frac{3}{2(n+2)}
   =\frac1n+\frac1{n+1}+\frac1{n+2}+\frac1{n(n+1)(n+2)}.              \tag{3}
$$
Subtract the two sides and multiply by $2n(n+1)(n+2)$ to check it. Each left term can use four occupied denominators near $8n/3$. This is inside the nearly full interval, since $8/3<e$. The last term on the right has a cubic denominator. We account for a collision there in §3.

## 1. Close divisors of opposite residues modulo three

For every fixed $\eta>0$, almost every $m$ has coprime divisors $a,b$ with
$$
             ab\mid m,\qquad 1<b/a<e^\eta,\qquad a+b\equiv0\pmod3.      \tag{4}
$$
The last condition needs an argument. The count of close divisor pairs without residue conditions does not by itself specify their signs modulo three.

**Unrestricted pairs on large squarefree factors.** Fix $Y$ and a positive window $\eta/4$. Almost every integer has a pair in that window made from two disjoint sets of primes above $Y$, with each prime used once. To see this, fix $B>Y$ and remove the full part supported on primes at most $B$. For fixed $B$ this removed part is bounded outside a set of arbitrarily small upper density. Indeed, cap each of the finitely many prime exponents at $K$, with exceptional upper density at most $\sum_{p\le B}p^{-K-1}$. For each of the finitely many possible removed parts $d$, the integers $m=dj$ with $j$ failing the close-divisor theorem have density zero. Its coprime pair divides $j$. The upper density of a square factor $p^2\mid m$ at some $p>B$ is at most $\sum_{p>B}p^{-2}$. Send $K$, then $B$, to infinity. The close-divisor input follows from Theorem 1.1 of Raouj, Stef and Tenenbaum. It actually supplies a power of $\log j$ pairs in a shrinking window. [Raouj, Stef and Tenenbaum, definitions and Theorem 1.1](https://tenenb.perso.math.cnrs.fr/PPP/RST.pdf)

**Pass to independent prime indicators.** Select each prime $p$ independently with probability $1/p$. For any finite list of squarefree products, the probability that at least one product is entirely selected equals the natural density of its set of multiples, by the Chinese remainder theorem. Davenport and Erdős proved that the lower natural density of an arbitrary set of multiples is the limit of the densities for finite sublists. Apply this to the squarefree products $ab$ just obtained. With probability one a selected close pair exists past $Y$. Intersect over integer $Y$. Almost surely there are such pairs past every bound. This use of the theorem prevents passing from density one on integers to a product probability by an unjustified interchange of limits. [Davenport and Erdős, Theorem 1(b)](https://www.renyi.hu/~p_erdos/1936-04.pdf)

**Pair primes, then restore their residues.** Write $p_j$ for the $j$-th prime congruent to $1\bmod3$ and $q_j$ for the $j$-th congruent to $2\bmod3$. The fixed-modulus prime estimate $\pi(x;3,r)=\operatorname{Li}(x)/2+O(x/\log^2 x)$ gives
$$
              |\log(q_j/p_j)|\ll 1/\log p_j.
$$
Indeed, from $x=p_j$ take an interval of length $C x/\log x$ in each direction. Choose a fixed $C$ so that the change in the main term, asymptotic to $C x/(2\log^2 x)$, exceeds the sum of the two error bounds. The endpoints bracket the $j$-th prime of the other class. [Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.3, equation (1.13)](https://arxiv.org/pdf/1802.00085)

Reveal only the number of selected primes in each pair $\{p_j,q_j\}$, called its occupancy. Almost surely only finitely many pairs have occupancy two, since $\sum_j1/(p_jq_j)<\infty$. Also, almost surely
$$
          \sum_{j:\ {\rm occupied}}|\log(q_j/p_j)|<\infty .
$$
Its expectation is at most $\sum_j(1/p_j+1/q_j)|\log(q_j/p_j)|\ll\sum_p1/(p\log p)<\infty$. In the last sum the primes between $2^k$ and $2^{k+1}$ contribute $O(1/k^2)$ by $\pi(x)\ll x/\log x$. Thus, past a sufficiently large index, replacing every selected prime in any disjoint numerator and denominator by its label $p_j$ changes the log ratio by less than $\eta/4$.

For almost every occupancy sequence, past every index there are two disjoint subsets of singleton labels, with nonempty union, whose signed log sum has absolute value below $\eta/2$. This follows from the unrestricted pairs past every bound, the finite number of double selections and the preceding tail estimate. The resulting property depends only on occupancies. Pick infinitely many rows of such subsets with disjoint supports using occupancies alone. For example, minimize the largest new index, break ties lexicographically, and start the next search beyond that index. Under the conditional product law the actual prime at each singleton is independent of those at other singletons, with
$$
    \mathbb P(p_j\text{ chosen}\mid\text{singleton})
                  =\frac{q_j-1}{p_j+q_j-2}\ \longrightarrow\frac12 .
$$
For each sufficiently late row the probability of opposite residues in the two products is at least $1/3$. Condition on every choice in the row except one. Flipping the last choice flips the sign of the product of residues, whether it appears above or below the fraction bar. Rows use disjoint indices, so almost surely infinitely many succeed. The restored log ratio has absolute value less than $\eta$ for late rows. The two products differ, and ordering them gives (4).

The successful event is a union of finite divisibility conditions. Its probability is one, so a finite subunion can have probability more than $1-\varepsilon$ for every $\varepsilon>0$. The Chinese remainder theorem transfers that finite subunion back to ordinary integers. This proves (4).

## 2. Four occupied terms for each endpoint

Set $\rho=101/100$, and choose a fixed seed $a<b$ from (4) with $1<b/a<\rho$. Write $m=abj$. For each reduced ratio $R=v/u$ with $1<R<\rho$, $uv\mid j$, set
$$
     w\in\{au,av,bu,bv\},\qquad
     x_w=\frac{2m(a+b)(u+v)}{3w}.
$$
All four are integers since $w\mid m$ and $3\mid a+b$. Their reciprocals sum to $3/(2m)$. Omit $R=b/a$ to make the weights distinct. With $B=b/a$, the normalized coordinates $x_w/m$ have the form
$$
             \tfrac23(1+B^{\pm1})(1+R^{\pm1}).
$$
Each is strictly monotone in $R$. All lie strictly between $2.6$ and $2.70$. The two extreme bounds follow by inserting $\rho^{-1}$ or $\rho$ in both factors. In particular one forbidden integer blocks at most four rows.

Write $\theta=\log3-1>0$ and fix $0<\gamma<\theta$. On relative density one of the multiples of this fixed $ab$, the uncolored close-divisor theorem supplies at least $(\log j)^\gamma$ choices before omitting $R=B$. Use Theorem 1.1 with $1-\log3<\alpha<0$ and $\theta+\alpha>\gamma$, then remove the identity ratio and one orientation. By §1, finitely many seed progressions cover lower density $1-\varepsilon$ for arbitrary $\varepsilon$. Removing the zero-density exceptional subsets of these finitely many progressions gives enough rows at almost every $m$. More explicitly, for any $0<\gamma'<\gamma$ the number on the good multiples exceeds $(\log m)^{\gamma'}$ for large $m$, because the finitely many seed moduli are fixed. Take $\varepsilon\downarrow0$.

Use this conclusion at $m=n$ and $m=n+2$ by intersecting two sets of density one. Start with any optimum at cutoff $n+3$. For all large $n$ the candidate positions for both endpoints belong to a fixed closed interval strictly inside $(n+3,e(n+3))$ on the linear scale, for instance $[2.59(n+3),2.71(n+3)]$. The interior-hole bound leaves only $O(\log\log n)$ forbidden positions. Each forbids at most four rows for a fixed seed. Select an occupied row for $n$, then add its four coordinates to the forbidden set for $n+2$. An occupied, disjoint second row remains. This works simultaneously for every optimum at each good cutoff.

## 3. The cubic correction and the pair count

Remove the eight selected terms and insert $n,n+1,n+2$ and $T=n(n+1)(n+2)$. The three small entries were absent. Equation (3) preserves the mass. Before resolving a possible duplicate $T$, the length has fallen by four.

To resolve collisions, use the two bounds for a shortest list. There are $O(\log\log n)$ entries in $[n^{3/2},n^{5/2}]$ and $O(\log n)$ entries beyond $3n$. The band bound with a polynomial upper endpoint proves the first statement. The coarse harmonic-loss bound gives the second even for arbitrarily large denominators. These estimates still hold after the constant number of edits. Place the occupied positions between $n^{3/2}$ and $n^{5/2}$ on a log scale, with the endpoints added. A gap $(L,U)$ between consecutive marks has $U/L\ge \exp(c\log n/(1+\log\log n))$. In particular $U/L$ exceeds the number of entries above $L$, including multiplicity, for all sufficiently large $n$. Keep the low entries at most $L$. Every high entry is at least $U$. The positive mass of the whole high multiset is below $1/L$. It contains $T>n^{5/2}$.

Remove repeated high entries as follows. For two copies of an even $d$, use $d/2$. For two copies of an odd $d\ge3$, use $(d+1)/2$ and $d(d+1)/2$. Both identities preserve mass, and the length cannot grow. At a fixed length the sorted tuple decreases lexicographically, so the process terminates. Every resulting denominator exceeds $L$ by the high mass bound. Thus the corrected set has distinct entries, stays above the cutoff, and has length at most $k(n+3)-4$. This proves (1), including when an optimum already contains the cubic denominator. [Takenouchi's duplicate removal, Appendix A.1](https://arxiv.org/html/2611.33241v1#A1)

To obtain (2), mark both positions of each $11$ pair. A one-step can be marked twice only in the middle of $111$. The number of such triples is $o(X)$ by (1). Hence $2A_{11}(X)\le(3-e)X+o(X)$. Row and column sums of the pair counts follow from the one-step law, with $o(X)$ exceptions and $O(1)$ endpoint terms. No independence or joint limit is used.


## Checks and scope

At cutoff 18, Kyunghan Bae and Nguyen Trong Nhan supplied different shortest lists. Of all 191 splits of $1/18$ into three larger distinct unit fractions, Bae’s list permits one and Nhan’s permits none. Thus a shortest list can block every split at a particular cutoff. The two density theorems admit exceptional cutoffs. The exact density of two consecutive one-steps is open. [Reviewed lists and credits](https://www.erdosproblemaday.com/day/295-k17-exact)

Run the two standard-library programs from this folder. The first checks the splits and several exact minima. The second tests the three-step edit and its collision rules. The Lean files verify finite identities and counting lemmas used in the argument. The density statements use the analytic proofs above. [One-step checker](check_frequencies.py) · [Three-step checker](check_three_steps.py) · [Lean identities](ThreeSteps.lean)

## Acknowledgments

Jacob Branch directed this research. OpenAI Codex (GPT-6.2 Astra) developed the proofs, wrote the computational checks and helped prepare the manuscript. Separate Codex runs audited the arguments. Independent human review is pending.
