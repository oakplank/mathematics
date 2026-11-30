# When is the two-factorial excess exactly one?

Jacob Branch (@oakplank), with proof development and checks by Codex. Research preprint, 29 November 2026.

Let $g_2(n)$ be the largest $a+b-n$ for which $a,b$ are positive integers and $a!b!\mid n!$. For all sufficiently large $n$,

$$g_2(n)=1\quad\Longleftrightarrow\quad n=2^j-1\text{ or }n=2^j-3\quad\text{for some integer } j\ge1.$$

In particular $\#\{n\le x:g_2(n)=1\}=2\log_2 x+O(1)$. At every other sufficiently large cutoff there are $\gg n/(\log\log n)^2$ ordered pairs with $a+b=n+2$ and $a!b!\mid n!$. The proof below does not give a numerical threshold for the classification.

Erdős and Graham asked about the average and the typical order of $g_k(n)$. Carnahan identified the family $2^j-1$ in 2013. Li used Kummer's carry criterion and a sieve for large primes to study typical logarithmic gains. At excess two, a sieve at every odd prime gives the classification at each sufficiently large input. [Carnahan's argument](https://mathoverflow.net/questions/137920/how-ab-can-grow-when-ab-mid-n/138124#138124) · [Li, §§2 and 8](https://arxiv.org/html/2606.23661v2)

## Excess two and the binary test

The pair $(1,n)$ gives $g_2(n)\ge1$. Decreasing either argument preserves factorial divisibility. Thus $g_2(n)\ge2$ exactly when some pair with sum $m=n+2$ works. For $b=m-a$ the condition is

$$m(m-1)\mid\binom ma.$$

Kummer's theorem counts the $p$-adic valuation of this binomial coefficient as the number of borrows when subtracting $a$ from $m$ in base $p$. Number the digit positions starting at zero.

When $m=2^j-1$, every binary digit is one and no subtraction from $m$ by $0\le a\le m$ needs a borrow. For $m\ge3$, $m(m-1)$ is even. When $m=2^j+1$ with $j\ge2$, position zero cannot borrow and the leading position cannot borrow. So there are at most $j-1$ borrows, while $2^j\mid m-1$. These give the stated two infinite families, allowing the overlap at the smallest indices.

For all other sufficiently large $m$, use the following sufficient binary conditions.

* If $m$ is even, take any odd $a$. A borrow starts at zero and runs through the trailing $v_2(m)$ zero digits.
* If $m\equiv1\pmod4$, write $m=2^j q+1$, $j\ge2$, $q\ge3$ odd. Take $a\equiv2\pmod4$ with bit $j$ equal to one. A borrow starts at position one and runs through the zero digits up to $j-1$. At $j$, subtracting a one and the incoming borrow from a one requires a further borrow. These give $j=v_2(m-1)$ borrows.
* If $m\equiv3\pmod4$, write $m=2^j q-1$, $j\ge2$, $q\ge3$ odd. The bit at $j$ in $m$ is zero. Take $a$ with bit $j$ equal to one. This gives the one borrow required by $v_2(m-1)=1$.

These choices contain disjoint arithmetic progressions in $[2,m-2]$ of total length $\gg m$, each with a power-of-two step and at least $c\sqrt m$ elements for an absolute $c>0$. For even $m$ use the odd progression. For odd $m$ put $H=2^j$. If $H\le\sqrt m$, use each admissible residue modulo $2H$ separately. There are at least $H/4$ such residues, each with $\gg m/H$ choices. If $H>\sqrt m$, use every full band $[(2i+1)H,(2i+2)H)$, $i\ge0$, below $m-2$. There are at least $(q-1)/2$ such bands for either sign when $m$ is large. Within each band keep the progression $a\equiv2\pmod4$ when required. This retains $\gg H$ elements per band and $\gg m$ in total.

## The odd primes can all be satisfied on the same progression

For an odd prime $p\mid m$, forbid $a\equiv0\pmod p$. For an odd prime $p\mid m-1$, forbid $a\equiv0,1\pmod p$. In either case write $i=0$ or $1$, respectively, and $h=v_p(m-i)$. The units digit of $m$ is $i$. Each allowed $a$ has a larger units digit, so subtraction starts a borrow. The next $h-1$ digits of $m$ are zero, so the borrow continues for at least $h$ positions. This supplies the full odd part of $m(m-1)$.

On any one of the binary progressions let $K$ be its length and let $\omega$ count the distinct odd primes dividing $m(m-1)$. If $t_p$ is the number of forbidden residues, inclusion-exclusion counts the survivors as

$$K\delta+O(3^\omega),\qquad \delta=\prod_{p}(1-t_p/p).$$

Indeed the step is coprime to every odd prime, so each specified set of residue choices corresponds to one class in the progression index modulo the product of those primes. Its count has absolute error at most one. Summing the errors gives at most $\prod_p(1+t_p)\le3^\omega$. The product of $\omega$ distinct primes is at least $\omega!$ and at most $m^2$. Thus $3^\omega=m^{o(1)}$. Also $\delta\ge3^{-\omega}$. Since $K\gg\sqrt m$, the count is at least $K\delta/2$ uniformly for all sufficiently large $m$. Summing over the disjoint progressions gives $\gg m\delta$ witnesses and proves the classification.

For the claimed multiplicity, use

$$1-2/p=(1-1/p)^2\bigl(1-1/(p-1)^2\bigr).$$

The product of the last factors over all odd primes is positive. With $Y=\log(m^2)$, Mertens' product theorem gives $\prod_{p\le Y}(1-1/p)\gg1/\log Y$. The sum of $1/p$ over larger prime factors of $m(m-1)$ is at most $\log(m^2)/(Y\log Y)=1/\log Y$. Hence $\delta\gg1/(\log\log m)^2$. Finally each of the two powers-of-two families contributes $\log_2 x+O(1)$ distinct cutoffs through $x$, and their intersection is finite.

## Exact checks and scope

The [checker](check_g2_one.py) tries the sufficient congruences at each small cutoff. When these yield no witness outside the two proved families it tests every binomial coefficient. Through $n=7997$ the other exceptions are $2,4,8,14,19$. At $n=11$ the sufficient conditions reject every pair, although $a=6$, $b=7$ works. The five small exceptions and the asymptotic result do not exclude further isolated exceptions between this check and the proof's threshold.

As a separate control, direct factorial division over all $63^2$ argument pairs gives $g_2(63)=1$. A July 2026 forum comment reports $g_2(2^6-1)=8$. The binary obstruction above gives one for this input. The OEIS entry records the definition. [Forum discussion](https://www.erdosproblems.com/forum/thread/400) · [OEIS A400979](https://oeis.org/A400979)

The CSV accompanying that comment already records the correct value at 63. The discrepancy is in the forum text. [Pinned numerical table](https://github.com/peter-rich/erdos-problem-400-numerics/blob/2690d205c411f85c797e9f82505f232109dc5757/g2%20values.csv)
