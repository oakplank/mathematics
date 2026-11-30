# How many pairs attain a fixed factorial excess?

Fix $r\ge2$, set $m=n+r$ and $W=(n+1)\cdots(n+r)$. Use the notation and local divisibility tests of the [fixed-excess theorem](fixed-excess.md). There are constants $\kappa_r,c_r>0$ such that, for all sufficiently large $n$ passing the criterion in (1) of that theorem,
$$
\#\{a:\ \kappa_r m\le a\le(1-\kappa_r)m,\quad a!(m-a)!\mid n!\}
\ \ge\ c_r n\prod_{\substack{p>r\\p\mid W}}(1-r/p)
\ \gg_r\frac{n}{(\log\log n)^r}.
$$
At a failing input the count is zero, by Farhi's identity. The count is for ordered pairs. Exchanging the two entries costs at most a factor of two if unordered pairs are desired.

**Intervals for the large periods.** From any sequence of passing inputs tending to infinity extract a subsequence on which every $\log q_p/\log n$ has a limit $\rho_p$. The main proof gives $\sum_{p\le r}\rho_p\le1$. Choose $\beta>0$, depending only on $r$, with $16\beta\le1$ and $16\beta\le p^{e_p}/q_p$ for every $p\le r$. This is possible because $h_p-e_p$ is bounded in terms of $r$. For a positive-scale prime ($\rho_p>0$) consider the interior condition
$$ \{a/q_p\}\in[1-4\beta,1-2\beta]. \tag{A} $$
Here $\{x\}$ denotes the fractional part. This leaves a margin of at least $2\beta$ within the required high-digit band.

First suppose all positive $\rho_p$ are strictly below one. For $a$ ranging over the integers in $[m/4,3m/4]$, the vector of fractional parts at these primes becomes uniformly distributed on its torus. To check Weyl's criterion, fix a nonzero integer frequency vector, omit its zero coordinates, and write $\lambda=\sum_i d_i/q_i$ and $B=\prod_i q_i$. We claim that for every $\epsilon>0$, eventually
$$ |\lambda|\ge n^{-\epsilon}/\min_i q_i. $$
For a single term this is immediate. Otherwise take the primitive integer vector with coordinates $y_i=B/q_i$, all units outside the fixed set $S$ of the denominator primes. After taking a subsequence if necessary, fix an index $i_0$ minimizing $q_i$. At infinity use the linear form $\sum_i d_i y_i$ together with all coordinates except $y_{i_0}$. At every prime in $S$ use the coordinate forms. Each system is linearly independent. By the product formula the product of the absolute values of the forms at these places is exactly $q_{i_0}|\lambda|$. The height is at most $B\le(m+1)^{|S|}$. If the claimed inequality failed infinitely often, the rational $S$-adic Subspace Theorem would place infinitely many such vectors on a fixed rational hyperplane. After clearing denominators, its equation $\sum_i c_i B/q_i=0$ forces $q_i\mid c_i$ for every $i$ by reduction modulo $q_i$. Since all these $q_i$ tend to infinity, this contradicts nontriviality. This proves the claim. [Evertse, Theorem 1.1](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf)

Now $\lambda\to0$ and $n|\lambda|\to\infty$, so the normalized geometric sum on the indicated interval tends to zero. Weyl's criterion gives (A) at all positive-scale primes for $\gg_r n$ integers there. The limiting fraction is $(2\beta)^s$ within that interval if there are $s$ such primes. With no such primes simply retain the interval.

If one $\rho_p=1$, it is the only positive limit. Put $q=q_p$. For $q\le m/8$ there are at least $m/(4q)$ complete periods inside $[m/4,3m/4]$. Their interior bands (A) have total length $\gg_r m$. For $q>m/8$ take (A) in the first period. It has length $2\beta q\gg_r m$, its lower endpoint exceeds $m/16$, and its upper endpoint is at most $(1-2\beta)(m+1)\le(1-\beta)m$ for large $m$. Thus also in this case $\gg_r n$ integers satisfy the interior conditions with both arguments bounded below by a fixed multiple of $m$.

In every case overlay an integer grid of blocks of length $L=\lfloor n^\delta\rfloor$, with $0<\delta<\min(1,\min_{\rho_p>0}\rho_p)$ along this subsequence (use $\delta=1/2$ if there are no positive limits). Keep each block meeting one of the interior points above. Since $L=o(q_p)$ at every positive-scale prime, every integer in each kept block satisfies that prime's high-digit band. The kept blocks cover $\gg_r n$ integers. After slightly decreasing the constant for the central interval, all their entries and their complements are at least $\kappa_r m$, with $\kappa_r$ depending only on $r$.

**The remaining congruences.** Impose $a\equiv-1\bmod p^C$ at each $p\le r$ as in the main proof. At the zero-scale primes also impose their high-digit bands. These conditions leave $\gg_r M$ classes modulo
$$
M=\prod_{\rho_p>0}p^C \prod_{\rho_p=0}p^{\max(C,h_p)}=n^{o(1)},
$$
where both products range over $p\le r$. Indeed at a zero-scale prime with $e_p\ge C$, exactly $p^{e_p-C}$ residues in the last $p^{e_p}$ positions modulo $q_p$ satisfy the low-digit restriction. This gives a fixed positive fraction because $h_p-e_p$ is bounded. If $e_p<C$, the local modulus is bounded in terms of $r$ and the class $-1$ works. The Chinese remainder theorem multiplies these fractions.

Write $\mathcal P=\{p>r:p\mid W\}$, $w=|\mathcal P|$, and $\mathfrak S=\prod_{p\in\mathcal P}(1-r/p)$. Within a kept grid block and a permitted class modulo $M$, exclude $a\bmod p=0,\ldots,r-1$ for $p\in\mathcal P$. Inclusion–exclusion on its arithmetic progression gives $(L/M)\mathfrak S+O((1+r)^w)$ survivors, uniformly in the block and class. Here $w=O_r(\log n/\log\log n)$ by $w!\le W$, and $\mathfrak S\ge(r+1)^{-w}=n^{-o(1)}$. Summing over the permitted classes, the main term is $\gg_r L\mathfrak S$ while the absolute error is $n^{o(1)}$. Summing over the blocks proves the first lower bound. Its positive constant is uniform in the original inputs: the interior box volumes, centrality margin, and permitted local fractions all have bounds depending only on $r$. The exponent $\delta$ and the convergence thresholds may depend on the extracted subsequence. If the global lower bound failed, a subsequence violating the same fixed constant would contradict this argument.

For $r<p\le\log n$, the ratio $(1-r/p)/(1-1/p)^r$ has logarithm $O_r(p^{-2})$, apart from finitely many harmless primes. Mertens' product bound therefore gives $\prod_{r<p\le\log n}(1-r/p)\gg_r(\log\log n)^{-r}$. Dropping primes increases this product. For $p\in\mathcal P$ larger than $\log n$, the sum of $1/p$ is at most $w/\log n=o(1)$, so their factors contribute $1-o(1)$. This proves the second lower bound. [Mertens' product theorem](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/)
