# A density-one coefficient of 1.26 for two factorials

Jacob Branch (@oakplank), with proof development by Codex. Research preprint, 29 November 2026.

For a set of positive integers $n$ of natural density one there are positive integers $a,b$ such that

$$a!b!\mid n!,\qquad a+b-n\ge\frac{63}{50}\log n.\tag{1}$$

For example, $7!\,6!=10!$, and the two arguments add to $13$, an excess of three. The theorem measures how large an excess is guaranteed as $n$ grows. Density one means that the fraction of exceptions among $1,\ldots,X$ tends to zero. The last section extends the improvement to every fixed number of factorials. A [separate pointwise result](pointwise-constant.md) determines how large the leading coefficient can be along exceptional choices of $n$ when there are two factorials.

Consequently the lower limit of $\sum_{n\le x}g_2(n)/(x\log x)$ is also at least $63/50$. Li and Korsky's earlier density-one lower coefficient was $3/\log12=1.2072888\ldots$. In July 2026 arkyang suggested on the forum that the coefficient exceeds $1.25$. The argument here proves a lower bound above that value. Whether $g_2(n)/\log n$ tends to a single constant in density remains open. [Li, Theorems 1.1–1.4](https://arxiv.org/html/2606.23661v2) · [Erdős Problem 400, discussion](https://www.erdosproblems.com/forum/thread/400)

We use the lattice count, the shift-uniform digit estimate, and the sieve over primes from [the proof of the first density improvement](density-improvement.md). The needed bounds for the upper digits of the residual are proved in [the mixed-block lemma](mixed-block.md), whose finite inequalities have an [exact rational checker](check_mixed_blocks.py).

## Making one correction a multiple of a power of five

Write $Q=27$, and let $X$ tend to infinity. Put

$$L=\lfloor0.9857\log_2X\rfloor,\quad M=\lfloor0.8435\log_3X\rfloor,\quad K=\lfloor0.0141\log_5X\rfloor,$$
$$F=5^K,\qquad A=2^L F,\qquad B=3^M.$$

Thus $A\asymp X^{0.9998}$, $B\asymp X^{0.8435}$ and $AB\asymp X^{1.8433}$. Take $T$ and $T_0$ to be the largest powers of $Q$ at most $X^{0.84331}$ and $X^{0.01412}$, respectively. In particular $T<\min(2^L,3^M)$ for large $X$.

For a uniform integer $d$ in $[0,T)$, run the mixed-block algorithm down to scale $T_0$. Write $e_h,f_h$ for the two upper contributions and $R$ for the residual. We use three properties of the algorithm:

1. $e_h+f_h+R=d$, with nonnegative summands and $R<T_0$.
2. Given the processed block digits, $e_h$ is determined and $R$ is uniform on $[0,T_0)$. The binary contribution at a block is a fixed choice depending on its digit and scale. The subsequent update of its lower remainder is a translation modulo the next scale. This is why conditioning on the processed digits is permissible. The argument does not condition on the ternary overflows.
3. In probability, $s_2(e_h)\le(0.1955+o(1))\log(T/T_0)$ and $s_3(f_h)\le(0.4885+o(1))\log(T/T_0)$. The mixed-block proof averages the scale phase over this consecutive interval of block indices. Its length tends to infinity, and irrational rotations are equidistributed uniformly in the initial phase. The variance estimate in that proof is uniform in the initial and stopping indices. Here $\log(T/T_0)=0.82919\log X+O(1)$.

For each processed digit prefix choose a positive integer $e_\ell\equiv-e_h\pmod F$ in $[X^{0.01411},2X^{0.01411}]$ with

$$s_2(e_\ell)\le\left(\frac{0.01411}{2\log2}+o(1)\right)\log X.\tag{2}$$

To see that such a choice exists uniformly in the prefix, write $e_\ell=Fw+h$ with $0\le h<F$ the required residue. The interval gives $\asymp X^{0.00001}$ consecutive values of $w$ of that same order, and $F$ is a power of five bounded by a fixed power of their count. Apply the shift-uniform fixed-prime estimate (4) of the first density proof in base two. For any fixed tolerance, all but a fraction tending uniformly to zero of these candidates obey the corresponding digit bound. One may select a candidate minimizing $s_2(e_\ell)$, breaking ties by its integer value. This proves (2) and makes the choice depend only on the processed prefix.

Given that prefix, $R<e_\ell$ has probability $O(X^{-0.00001})$. Discard these residuals. On all others put $f_\ell=R-e_\ell$. Its conditional law is uniform on $[0,T_0-e_\ell)$, whose length is $(1-o(1))T_0$ uniformly. Therefore

$$s_3(f_\ell)\le\left(\frac{0.01412}{\log3}+o(1)\right)\log X\quad\text{in probability}.\tag{3}$$

For example, the full interval $[0,T_0)$ has independent uniform base-three digits, as $T_0$ is a power of $27$. Removing its last $o(T_0)$ points preserves the digit estimate. Set $e=e_h+e_\ell$ and $f=f_h+f_\ell$. They satisfy $e+f=d$ and $F\mid e$. Digit sums are subadditive, so the bounds above show, for $1-o(1)$ of all residuals,

$$\frac{s_2(e)}{\log X}\le 0.1955(0.82919)+\frac{0.01411}{2\log2}+o(1),\qquad \frac{s_3(f)}{\log X}\le 0.4885(0.82919)+\frac{0.01412}{\log3}+o(1).\tag{4}$$

In expressions for the discarded residuals one may set $e=0,f=d$. Such residuals account for $o(1)$ of the product box used below.

## The five-adic digit budget

Put $r=\lceil(63/50)\log(2X)\rceil$. For each $n\in[X,2X]$ count the representations

$$Au\in[X/4,X/2),\quad 0\le d=Au+Bv-n-r-2<T.$$

The count is $(1/4+o(1))XT/(AB)$ uniformly in $n$. Here are the changes in the short-interval lattice proof. The determinant is $D=AB/(XT)\asymp X^{-0.00001}$. A vector of norm at most $X^{-0.0000075}$ would give $x=Au,y=-Bv$ with $|x|\le X^{1-0.0000075}$ and $|x-y|\le X^{0.8433025}$. Both $A$ and $B$ exceed this last scale, so both coordinates of a nonzero vector are nonzero. Use the forms $(x,x-y)$ at infinity and $(x,y)$ at the three finite places $2,3,5$. The product is at most $|x||x-y|/(AB)\ll X^{-0.000005}$. The Subspace Theorem gives finitely many lines, and $\gcd(A,B)=1$ excludes each line as before. Minkowski's second theorem then bounds the second minimum by $O(X^{-0.0000025})$, so fundamental tiles again have diameter tending to zero. [Schlickewei's theorem, in Evertse, Theorem 1.1](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf)

Set $a=Au-1-e$, $b=Bv-1-f$. In the independent product box $Au\in[X/4,X/2)$, $Bv\in[X/3,2X]$, $0\le d<T$, all three integers $a,b,n=a+b-r$ have size comparable to $X$. The numbers of choices of $u,v$ satisfy $U\asymp X^{0.0002}$ and $V\asymp X^{0.1565}$. The definition of $d$ ensures the chosen sum for each target.

The exact same-base identities are

$$s_2(a)=L-s_2(e)+s_2(Fu-1),\qquad s_3(b)=2M-s_3(f)+s_3(v-1),$$
$$s_5(a)=4K+s_5(2^Lu-e/F-1).$$

The first two follow because $e<2^L$, $f<3^M$. The third follows because $F\mid e$ and $a=F(2^Lu-e/F)-1$. Conditioned on the chosen $d$, the high parts obey the usual digit estimates. In the third identity, for example, $2^Lu\asymp X^{0.9859}$, while $e/F\ll X^{0.82921}$. The multiplier $2^L$ is coprime to five and is bounded by a fixed power of $U$. In the first identity the multiplier $F$ is prime to two and $Fu\asymp X^{0.0143}$. All other input digit sums have the usual mean for their length when the multiplier is prime to the base. This applies to $b$ at two and five, to $a$ at three, and to both inputs at all fixed primes above five. Uniformity for the shifts depending on $d$ follows from (4) of the first density proof.

The target $n$ has the usual digit-sum upper bound at all fixed primes outside $o(X)$ integers in $[X,2X]$. Using (4) above, the three lower coefficients for $s_p(a)+s_p(b)-s_p(n)$, in units of $\log X$, are consequently

$$C_2=\frac{1.9857-0.01411}{2\log2}-0.1955(0.82919)>1.26009,$$
$$C_3=\frac{1.8435-0.01412}{\log3}-0.4885(0.82919)>1.26011,$$
$$C_5=\frac{2(1.0141)}{\log5}>1.26019.$$

At each fixed $p\ge7$ the lower coefficient is $(p-1)/(2\log p)\ge 3/\log7>1.54$. All the inequalities have strict slack over $63/50$. The three numerical comparisons follow, for example, using $0.69314718<\log2<0.69314719$, $1.09861228<\log3<1.09861230$ and $1.60943791<\log5<1.60943792$. Legendre's formula now proves the factorial divisibility at every prime in any predetermined finite set outside $o(UVT)$ triples and $o(X)$ exceptional targets.

To handle growing primes apply the sieve in the first density proof with the shorter digit depth $t=\lfloor 0.00005\log_p X\rfloor$. For every $p$ beyond a sufficiently large fixed constant the independent residues of $a,b$ modulo $p^t$ differ from uniform in total variation by $O(p^t/U+p^t/V)=O(X^{-0.00014})$ uniformly in $d$. Choose that constant so large that $r/(p-1)<t/6$ uniformly up to $(\log X)^4$ for all sufficiently large $X$. The probability bounds for the carries and the largest prime-power valuation then again sum to $o(1)$ over these medium primes. At larger primes the same sieve costs $O(r^2\log X((\log X)^{-4}+1/V))=o(1)$ since such primes divide neither $A$ nor $B$. This proves divisibility outside the stated exceptions at every prime simultaneously. The uniform representation count and dyadic summation complete (1) exactly as in the first density proof.

## The gain persists for every fixed number of factorials

Let $c_0=3/\log12$. For every fixed integer $k\ge2$, the function $g_k$ from Erdős Problem 400 satisfies, on a set of natural density one,

$$g_k(n)\ge [1.26+(k-2)c_0]\log n.$$

The same coefficient bounds the normalized summatory lower limit from below. Li's lower coefficient for $k$ arguments was $(k-1)c_0$. Thus the increase in the proved coefficient is $1.26-c_0$ for each fixed $k$. [Li, Theorem 1.1](https://arxiv.org/html/2606.23661v2#S1.SS1)

For $k>2$ choose $c=c_0-10^{-5}/k$. Set $\ell_2=2c\log2-1$ and $\ell_3=c\log3-1$. Both are positive, and $\ell_2+\ell_3=c\log12-2<1$. Let $D=2^{\lfloor\ell_2\log_2 X\rfloor}3^{\lfloor\ell_3\log_3 X\rfloor}$. Choose $k-2$ further arguments $y_i=Dw_i-1$ independently with $Dw_i\in[X/(20k),X/(10k)]$. Each $w_i$ ranges over an interval whose length is a fixed positive power of $X$ up to constant factors. Repetition of factorial arguments is permitted in this problem.

At $p=2,3$, the forced suffix of $y_i$ and (4) of the first density proof give $s_p(y_i)/\log X\to c$ in probability. Indeed the suffix contributes $(p-1)\ell_p/\log p$, while the higher digits contribute $(p-1)(1-\ell_p)/(2\log p)$. The multiplier of $w_i$ in those higher digits is a power of the other prime. At every other fixed prime the limit is $(p-1)/(2\log p)\ge2/\log5>c_0$. These estimates hold jointly for the finitely many extra arguments and any fixed finite set of primes.

Use $r=\lceil[1.26+(k-2)c_0]\log(2X)\rceil$. For fixed extra arguments count the original two-coordinate lattice representatives for $n-\sum y_i$ in place of $n$. The lattice estimate is uniform over translations. Keep $Au\in[X/4,X/2)$; for $n\in[X,2X]$, every representative still has $Bv\in[X/3,2X]$, because $\sum y_i<X/10$ and $r+T=o(X)$. The order of the number of representatives per target is multiplied by the total number of tuples $(w_i)$. In Legendre's digit test the extra terms contribute $\sum s_p(y_i)$. For two and three the cost of using $c$ below $c_0$ is less than $10^{-5}\log X$, which fits inside each strict margin above $1.26$. The other fixed primes have positive margin as well. The target digit sum is estimated on the ordinary target interval, as before.

For completeness write $m=a+b+\sum y_i$. The left side of (5) in the first density proof becomes the valuation of the multinomial coefficient with these $k$ arguments. It is at least $v_p\binom{a+b}{a}$, since the ratio is another integer multinomial coefficient. Thus the two independent inputs still supply the direct carries at medium primes. When bounding $\max_{j<r}v_p(m-j)$, condition also on the extra inputs. The uniform interval count for $v$ is unchanged. Increase the fixed prime cutoff in terms of $k$ to ensure $r/(p-1)<t/6$.

At $p>(\log X)^4$, suppose $p^h\mid m-j$ with $0\le j<r<p$. If any argument $x$ has $x\bmod p>j$, then for each $1\le l\le h$ the sum of all argument residues modulo $p^l$ exceeds $j=m\bmod p^l$. Each such level contributes at least one in Legendre's floor formula for the multinomial valuation. It follows that this valuation is at least $h$, as required. A failure therefore requires both $a\bmod p<r$ and $b\bmod p<r$, already excluded outside a vanishing fraction by the two-coordinate sieve. Summing the bad tuples and using the uniform count per target proves the claim. The average bound follows by summing over the density-one set.
