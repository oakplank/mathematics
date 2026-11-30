# The exact uniform excess when the first primes are allowed

Jacob Branch (@oakplank), with proof development and checks by Codex. Research note.

Write $p_1=2,p_2=3,\ldots$ for the primes in increasing order. For a fixed integer $\ell\ge0$, put $q=p_{\ell+1}$ and $P=\prod_{i=1}^{\ell}p_i$, with $P=1$ for $\ell=0$. For $n\ge1$ define

$$G_\ell(n)=\max\{a+b-n:a,b\text{ positive integers},\ a!b!\mid n!P^n\}.$$

Allowing zero as a factorial argument gives the same maximum because $0!=1!$ and replacing zero by one increases the excess. The maximum exists since factorials eventually exceed $n!P^n$.

**Theorem.** For every fixed $\ell$,

$$\liminf_{n\to\infty}G_\ell(n)=p_{\ell+1}-1.$$

Every sufficiently large $n$ permits the excess $q-1$, even if both arguments must be between $n/4$ and $4n/5$. On the sequence $n=q^j-1$ the unrestricted maximum equals $q-1$ for all sufficiently large $j$.

On printed page 78, Erdős and Graham ask for excess greater than $d_\ell\log n$, with $d_\ell\to\infty$ as $\ell\to\infty$, under precisely this divisibility. Their wording leaves the quantifier on $n$ implicit. The catalogue uses infinitely many $n$ and credits Barreto and Leeham with a proof. Sothanaphan also gives a deduction for that reading in the appendix to his preprint. For the alternative requiring all sufficiently large $n$, Sothanaphan exhibited $n=q^j-1$ and announced the upper bound $2q$ for $\ell\ge2$. The exact constant above sharpens that obstruction. The centering of the arguments in the lower bound is an additional restriction. [Erdős and Graham, p. 78](https://mathweb.ucsd.edu/~ronspubs/80_11_number_theory.pdf#page=74) · [Problem 401](https://www.erdosproblems.com/401) · [Sothanaphan's January 2026 comment](https://www.erdosproblems.com/forum/thread/401#post-2914) · [Sothanaphan, arXiv:2601.07421v5, Appendix](https://arxiv.org/html/2601.07421v5)

## The exact unrestricted bound

For the lower bound take $a=n$ and $b=q-1$. Every prime factor of $(q-1)!$ divides $P$, and its exponent in $(q-1)!$ is fixed. Thus $(q-1)!\mid P^n$ once $n$ is sufficiently large. When $q=2$ the same conclusion holds with $1!=1$.

For the upper bound take $n=q^j-1$, $j\ge1$. If a pair had excess at least $q$, decrease one or both arguments one unit at a time to make its excess exactly $q$, keeping them positive. The factorial product continues to divide $n!P^n$. This reduction also covers starting pairs with an argument exceeding $n$. Now $m=a+b=n+q=q^j+q-1$. Since $q\nmid P$, the required divisibility would imply

$$v_q\binom ma\ \ge\ v_q\big((n+1)\cdots(n+q)\big)=j.$$

In base $q$ the units digit of $m$ is $q-1$, so subtracting $a$ from $m$ cannot borrow at the units position. Since $q^j\le m<q^{j+1}$, there are at most $j-1$ other positions that can borrow: the top position cannot borrow when $0\le a\le m$. By Kummer's theorem $v_q\binom ma\le j-1$. This contradiction proves the sharp upper bound.

## A balanced pair for every sufficiently large input

Set $t=q-1$, $m=n+t$ and $D=(n+1)\cdots(n+t)$. Choose $a$ from the integers in $[m/3,m/2]$ and take $b=m-a$. For all sufficiently large $n$, both $a,b$ are between $n/4$ and $4n/5$. It suffices to obtain $D\mid P^n\binom ma$.

Let $\mathcal L$ consist of the primes $p\mid D$ outside the first $\ell$ primes. Every $p\in\mathcal L$ is greater than $t$, so it divides exactly one factor $m-i$ with $0\le i<t$. Exclude the $t$ residues $0,\ldots,t-1$ for $a\bmod p$. If $p^h\mid m-i$, then $m\bmod p^s=i$ for $1\le s\le h$, whereas $a\bmod p^s\ge a\bmod p>i$. Kummer's theorem then gives at least $h$ borrows. Hence the full $p$-part of $D$ divides $\binom ma$.

It remains to find an $a$ outside all the excluded classes. Write $w=|\mathcal L|$ and let $U$ be the number of integers in $[m/3,m/2]$, so $U\asymp n$. Since $w!\le D\le(n+t)^t$, we have $w=O_t(\log n/\log\log n)$. By inclusion–exclusion and the Chinese remainder theorem the number of surviving choices is

$$U\prod_{p\in\mathcal L}(1-t/p)+O((t+1)^w).$$

Indeed, each set of $s$ primes prescribes $t^s$ joint residue classes, and the rounding error for each class is at most one. The product is at least $(t+1)^{-w}$ because all these primes exceed $t$. Thus the main term is $n^{1-o(1)}$ and the error is $n^{o(1)}$. For any of the first $\ell$ primes $p$, the exponent $v_p(D)$ is at most $t\log_2(n+t)<n$ for all sufficiently large $n$, and $P^n$ supplies this exponent. Every surviving pair therefore has the claimed divisibility. In fact there are $n^{1-o(1)}$ choices of $a$ in the displayed interval for every sufficiently large $n$.
