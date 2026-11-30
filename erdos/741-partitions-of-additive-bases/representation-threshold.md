# How many representations protect a sumset under a partition?

Jacob Branch (@oakplank), with proof development and checks by Codex. Research draft, 29 November 2026.

Let $r_A(n)$ count unordered pairs $a\le b$ of elements of $A\subseteq\mathbb N_0$ with $a+b=n$. Use natural logarithms. Two distinct pairs for the same $n$ cannot share an element.

In plain language, write each integer as a sum of two numbers from one set. Then color the numbers red or blue. How many different ways of making each integer guarantee that red–red sums and blue–blue sums both keep covering a positive fraction of the integers? The dividing scale is $\log\log n$. For example, if $30$ has representations $1+29$, $7+23$ and $11+19$, a random coloring gets three independent chances to make a red pair. The work is to control many different target integers together, since their representations can share numbers.

**Positive theorem.** If $r_A(n)\ge C\log\log n$ for all sufficiently large $n$, where $C>1/\log(4/3)$, a fair independent coloring of $A$ almost surely gives both colors self-sumsets of natural density one.

**Positive lower density for every constant.** If $r_A(n)\ge c\log\log n$ eventually for any constant $c>0$, a fair independent coloring almost surely gives both self-sumsets positive lower density. If $A$ has natural density zero, both self-sumsets almost surely have natural density one.

**Counterexample.** For every nonnegative function $g(n)=o(\log\log n)$ there is an exact basis $A$ of upper Banach density zero such that $r_A(n)\to\infty$ and $r_A(n)\ge g(n)$ for all sufficiently large $n$. In every red–blue coloring of $A$, one color's self-sumset has lower density zero.

**At the constant scale.** For every $\epsilon>0$ there is $c_\epsilon>0$ and an exact basis with $r_A(n)\ge c_\epsilon\log\log n$ eventually in which every coloring leaves some color's self-sumset with lower density at most $\epsilon$.

This concerns density of monochromatic sums. Erdős and Nathanson obtained coverage of *every sufficiently large integer* from a logarithmic representation bound. Larsen already disproved the basis-splitting question with divergent representation count in #871. Pauzner already disproved the unrestricted lower-density partition question associated with #741. The comparison here concerns the growth needed for density conclusions and the size of the failure in every coloring. [Erdős and Nathanson](https://combinatorica.hu/~p_erdos/1988-25.pdf) · [Larsen](https://arxiv.org/abs/2603.03472) · [Pauzner](https://github.com/google-deepmind/formal-conjectures/pull/7679)

Larsen's construction gives at least $\lfloor 10^{-8}n\rfloor$ representations outside the sequence $4^{j+1}$ for the sets $B$ used in his indecomposable cases. It actually admits a split giving both colors density-one self-sumsets: the failure probabilities below are summable outside those powers of four, which have density zero. The positive theorem here uses the Erdős–Nathanson coloring argument on the count of missing integers at powers of two. [Larsen, Theorem 2, property 3 and §3](https://arxiv.org/html/2603.03472v1)

## Proof of the positive theorem

Fix red. Each off-diagonal representation has probability $1/4$ of being red and the diagonal has probability $1/2$. Independence across disjoint pairs gives

$$\Pr(n\text{ lacks a red representation})\le(3/4)^{r_A(n)}.$$

Let $Z(N)$ count those missing integers up to $N$. Split the expectation at $\lfloor\sqrt N\rfloor$. For $\beta=C\log(4/3)>1$ the bound gives $\mathbb E Z(N)=O(\sqrt N+N/(\log N)^\beta)$. Markov's inequality at $N=2^j$ and the convergence of $\sum j^{-\beta}$ imply $Z(2^j)/2^j\to0$ almost surely by Borel–Cantelli. Apply this for each positive rational error tolerance. Monotonicity of $Z$ interpolates between consecutive powers of two. The same proof applies to blue, and both probability-one events hold simultaneously.

## Positive lower density for every constant

Write $a(N)=|A\cap[0,N]|$, and fix a color, say red. We first bound the probability that red misses many integers at a cutoff where $A$ is sparse. Let $N=2^j$, and put

$$I_N=[\lceil\sqrt N\rceil,N]\cap\mathbb N,\qquad m=\lfloor c\log\log\sqrt N\rfloor,\qquad t=\lfloor m/2\rfloor.$$

For all large $N$, fix $m$ unordered representations for each $n\in I_N$. Fix an integer $h>2/(c\log(4/3))$. An admissible ordered tuple of $h$ targets is built one target at a time. At each step we must be able to select $t$ of the new target's fixed representations that use none of the vertices already selected. Here a vertex is an element of $A$ in a representation. Take the first $t$ available representations in order of their smaller summand. These choices depend only on the targets, never on their colors.

Suppose the previously selected vertices form a set $V$. Then $|V|\le 2ht$. Summed over all targets in $I_N$, the number of fixed representations that meet $V$ is at most $|V|a(N)$. Indeed, an element of $V$ and its partner determine the target. A target that cannot extend the tuple loses at least $m-t+1$ of its fixed representations. There are therefore at most

$$\frac{|V|a(N)}{m-t+1}\le 2h\,a(N)$$

such targets after any admissible prefix. Fix $0<\epsilon<1$ and suppose $a(N)\le \epsilon N/(4h)$. If at least $\epsilon N$ targets of $I_N$ have no red representation, at each step at least $\epsilon N/2$ missing targets can extend the tuple. Thus at least $(\epsilon N/2)^h$ admissible tuples consist entirely of missing targets. Repetitions of targets are allowed, and each new selection must still use fresh vertices.

On the other hand, any fixed admissible tuple selects $ht$ representations with disjoint vertex sets. For an off-diagonal pair the probability of missing red is $3/4$, and for a diagonal pair it is $1/2$. Consequently the probability that all its targets are missing is at most $(3/4)^{ht}$. There are at most $N^h$ tuples, so counting their expectations gives

$$\Pr\bigl(|I_N\setminus(A_{\rm red}+A_{\rm red})|\ge\epsilon N\bigr)\le (2/\epsilon)^h(3/4)^{ht}\qquad\text{if }a(N)\le\epsilon N/(4h).$$

As $t=(c/2)\log\log N+O_c(1)$, the right side is $O_{c,h,\epsilon}(j^{-hc\log(4/3)/2})$, summable in $j$. Borel–Cantelli applies on the deterministic subsequence of cutoffs satisfying the displayed sparsity condition. The same bound holds for blue.

If $A$ has density zero, every sufficiently large dyadic cutoff satisfies the condition for each fixed $\epsilon$. Apply the bound with $\epsilon=1/k$ for $k\ge2$. At dyadic cutoffs each color misses $o(N)$ integers of $I_N$, and at most $\lceil\sqrt N\rceil$ further integers below $I_N$. The missing count is nondecreasing, so both self-sumsets have natural density one.

For arbitrary $A$, use $\epsilon=1/4$. At all sufficiently large dyadic cutoffs with $a(N)\le N/(16h)$, each color covers at least $N/2$ targets almost surely. At the other dyadic cutoffs, the strong law of large numbers on the increasing enumeration of $A$ gives $|A_{\rm red}\cap[0,N]|\ge a(N)/3$ eventually, and the same holds for blue. Let $b$ be the smallest red element, which exists almost surely. The translate $b+A_{\rm red}$ puts at least $|A_{\rm red}\cap[0,N]|-b$ elements in the red self-sumset through $N$. This is at least $N/(64h)$ eventually at each of these cutoffs. Apply this also to blue. Between consecutive powers of two, monotonicity of the covered count loses at most a factor of two in the limiting proportion. Both lower densities are therefore at least $1/(128h)$, as claimed.

**A joint condition on input size and multiplicity.** In the sparse case the same estimate allows $h$ to depend on $N$. Let $m_N=\min_{n\in I_N}r_A(n)$. If $a(N)=o(N)$, $m_N\to\infty$, and

$$\frac{N m_N}{a(N)\log\log N}\longrightarrow\infty,$$

then both colors' self-sumsets almost surely have natural density one. Fix $\epsilon>0$, use $h_N=\lfloor\epsilon N/(8a(N))\rfloor$ and $t_N=\lfloor m_N/2\rfloor$. For all sufficiently large dyadic $N$, the previous bound becomes $((2/\epsilon)(3/4)^{t_N})^{h_N}\le\exp(-c_0h_Nm_N)$ with an absolute $c_0>0$. Since $h_Nm_N/\log\log N\to\infty$, this is summable over $N=2^j$. In particular, if $a(N)=O(N/\log\log N)$, the condition $r_A(n)\to\infty$ already suffices for density one.

## Repeating each selected anchor slot

We modify the [exact-basis construction](exact-basis.md). The integers in each test still use rows $r$ modulo $q=7^d$. The permitted filler rows are the $d$-digit set $D$ with digits $0,1,3$. Thus $D-D$ covers all rows and $D+D$ covers fraction $(6/7)^d$. Retain the rule for choosing the test rows and the overlap of successive tests. The [finite verifier](check_exact_basis_rows.py) checks the repeated slots with two, three and five distinct unordered representations at the least-covered targets.

For the counterexample with prescribed representation count $g$, put

$$H(L)=\inf_{n\ge L}\frac{\log\log(n+16)}{1+g(n)}.$$

This function tends to infinity. At stage $i$ with previous endpoint $L$, choose an integer $d$ nondecreasing, rising by at most one per stage. Put $q=7^d$ and $s=d+1$. Increase $d$ when the resulting $qs\le\sqrt{H(L)}$ and $q\le L$; start at $d=1$. Both $d$ and $s$ tend to infinity and the inequalities hold eventually. Take $m=(L+q+i+100)^3$, $k=ms$. Plant $2k$ labeled anchors per row. The tests select $k$ anchors in each selected row as in the companion proof. At a test with its own prime $p$, put $w=\lceil p/s\rceil$. Assign the $s$ quotient offsets $0,w,\ldots,(s-1)w$ to the $k$ selected anchors in each row, **each offset to exactly $m$ different anchors**. Assign zero to every unselected anchor. Use $[0,w-1]$ for the permitted filler quotients modulo $p$.

Every target row is a selected row plus a filler row. For a fixed such pair of rows the $s$ intervals of length $w$ cover the entire quotient group after accounting for the row carry. Hence every integer in the test's coverage interval has at least $m$ choices of a representing anchor. Choose the preparation endpoint $X_0>2M$, where $M$ is the largest anchor. In all test coverage intervals the target exceeds $2M$. Thus these $m$ choices give $m$ distinct unordered pairs, since each chosen anchor is the smaller summand.

Use $m$ auxiliary anchors in every row modulo $q$, spaced by at least $i$ and all greater than $L+i$. These can be chosen polynomially bounded in $L+q+i+m$: for example take $u_j=W+(iq+1)j$ for $0\le j<mq$, with $W$ a multiple of $q$ above $L+i$ and below $L+i+2q$. Set $Y=2(L+\max_j u_j+1)$ and extend the previous stage's last filler rule through $Y$. For preparation insert multiples of $q$ above $L$ through $X_0+M$. For $Y<n\le X_0+M$, every auxiliary anchor of row $n\bmod q$ gives a prepared partner, and the target exceeds twice every auxiliary anchor. All $m$ pairs are distinct. In $(L,Y]$ the previous continuation preserves at least the previous stage's multiplicity: its last test was already in its coverage interval at $L$, and each of its certified representations of an integer through $Y$ uses elements no larger than $Y$. Initially use the full nonnegative integers as the preceding continuation. This also gives exact coverage of the finite initial segment. At the end of a stage retain its last test as the continuation. This proves the coverage and eventual divergence of the representation count.

Choose all test primes above $2k(Y+1)$ and place the CRT anchors above $Y+i$, as in the quantitative construction. We recall why the scales suffice. The number of tests is $J\le 2^{(2k+1)q}$. Successive applications of Bertrand's postulate give $\log p_{\max}=O(J+\log(kY))$. The logarithm of their product is at most $J\log p_{\max}$. Plant the CRT anchors at representatives bounded by a polynomial in $k,q,Y,i$ times this product. Choose $X_0$ polynomial in $J,M,q,p_{\max},k,Y$, above all of them and above $2M+Y$. For each next endpoint choose $X_j+1$ as the least multiple of $qp_j$ above $8(i+1)(X_{j-1}+M+1)$. Thus $\log(X_J+3)=O(\log(X_0+3)+J\log(i+2))$, whence

$$\log\log(X_J+3)\le C_0 kq=C_0msq$$

with an absolute constant for all sufficiently large stages. In the range $Y<n\le X_J$ this implies $g(n)+1\le C_1 m s q/H(L)\le C_1 m/\sqrt{H(L)}$. On $L<n\le Y$, the quantity $Y$ is polynomial in $L$, so $\log\log(n+16)\le\log\log(L+16)+O(1)$. With $H(L)$ at least the preceding value of $H$, the same calculation with the previous stage's parameters gives $g(n)\le m_{\rm prev}$ eventually. This proves the stated lower bound at every large integer.

For any coloring, the row lemma again supplies a test with all selected anchors the same color. At its endpoint, two small summands cost $O(1/i)$ and two stage fillers have row in $D+D$. The quotient of an unselected anchor is zero modulo $p$. All summands from previous stages, their continued tail, and the auxiliary anchors are at most $Y$. If any is the partner of a current filler, the quotient of their sum is in $[0,w+Y+1]\bmod p$ regardless of its row. This one interval also contains the possible quotients from unselected anchors. Its fraction is at most $1/s+O(1/k)$ because $p>2k(Y+1)$. Consequently the opposite color's fraction at this endpoint is at most

$$O(1/i)+(6/7)^d+1/s+O(1/k).$$

It tends to zero. Some color fails along infinitely many stages. Uniform sparsity follows exactly as in the companion proof from the increasing anchor spacing and the nested digit masks.

For the constant-scale example, fix $d$ and $s$ large enough that $(6/7)^d+1/s<\epsilon$. Use these same two parameters at all stages and continue taking $m=(L+q+i+100)^3$. The representation count is at least $m$ in the main part and at least $m_{\rm prev}$ in the transition. The scale estimate now gives $r_A(n)\ge c_\epsilon\log\log n$ eventually, with for instance any sufficiently small positive multiple of $1/(sq)$. The endpoint bound gives the claimed lower density for a color. The assertion here concerns the representation count and the colored sums.

**What a random coloring does in the uniformly sparse counterexample.** Almost surely *each* color has lower density zero and upper density one in its self-sumset. Indeed each color's probability of missing $n$ tends to zero because $r_A(n)\to\infty$. By averaging, the expected fraction missing also tends to zero. Along a deterministic subsequence the expectations for both colors are summable, so both fractions tend to zero almost surely along that subsequence. For the lower densities, changing finitely many colors changes a self-sumset by at most a finite union of translates of $A$ and a finite set. This has density zero since $A$ has upper Banach density zero. Thus the event that red has lower density zero is a tail event for the independent colors. The same holds for blue. At least one event occurs in every coloring, and symmetry gives each probability at least one half. Kolmogorov's zero–one law gives each probability one.
