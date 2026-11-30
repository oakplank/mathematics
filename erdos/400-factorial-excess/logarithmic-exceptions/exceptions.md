# Power savings for small factorial excess

Jacob Branch (@oakplank) · Research draft, 29 November 2026.

For positive integers $n$ and $k\ge2$ define $g_k(n)=\max (\sum_i a_i-n)$ over positive integer tuples satisfying $\prod_i a_i!\mid n!$. The logarithm is natural.

**Theorem 1.** For each fixed $k\ge2$ and $c<3(k-1)/\log12$ there is $\delta>0$ such that
$$\#\{n\le x:g_k(n)<c\log n\}\ll_{c,k} x^{1-\delta}.$$
The proof gives a positive power in the exceptional count. The general threshold inherits the effectivity limitation of the fixed-prime digit theorem used below. Li proved $o(x)$ throughout this coefficient range and asked for an effective power saving in Question 9.5. Li credits Sam Korsky with independently announcing the coefficient. [Li, Theorem 1.1 and §9](https://arxiv.org/html/2606.23661v2)

**Theorem 2.** For $k=2$, the exponent, constant and starting threshold can all be made effective for every
$$c<C_0=\frac{10}{10\log2+\log3+\tfrac12\log5}=1.1318871448\ldots.$$
Theorem 2 uses elementary digit counting on progressions and sufficient borrow tests. Neither theorem identifies the typical or average leading coefficient in Erdős #400.

## 1. Counting on a single target

It suffices to consider $0<c$ and one dyadic interval $X<n\le2X$. Set $r=\lceil c\log(2X)\rceil$, $m=n+r$, and $W=(n+1)\cdots(n+r)$. For any tuple with $\sum a_i=m$, divisibility is equivalent to $v_p\binom{m}{a_1,\ldots,a_k}\ge v_p(W)$ for every prime $p$. At a fixed prime we can equivalently use the digit-sum criterion $\sum_i s_p(a_i)-s_p(n)\ge r$, by Legendre's formula. Here $s_p(v)$ is the sum of the base-$p$ digits of $v$.

We use the [target sieve](target-sieve.md). For every fixed $\kappa>0$, after removing $O(X^{1-\delta})$ targets, on every progression of at least $X^\kappa$ candidates for one coordinate, with step divisible only by primes at most $P$, all but $o(1)$ of the choices satisfy the required valuation inequalities at all primes above $P$. The cutoff $P$ depends on $c,k,\kappa$ and can be enlarged. The progression can depend on the other coordinates and the target.

Two elementary digit estimates will be used. For a fixed $p$ and $y\asymp X^b$ with fixed $b>0$, among the integers in $[0,Ky]$ at most $O_{K,p,\epsilon}(y^{1-\gamma})$ deviate by more than $\epsilon\log X$ from $\frac{p-1}{2}\log_p y$ in digit sum. This follows by embedding the interval in $[0,p^d)$ with $p^d\asymp y$ and applying Hoeffding's inequality to the independent digits there. The same proof for residues modulo $p^J$ applies to any translate of $n$ on an interval of length $X$ when $p^J\asymp X^b$ and $b\le1$. Each residue occurs at most $X/p^J+1$ times.

For Theorem 1 we also use the shift-uniform form of Li's $S$-unit digit theorem. If a finite set $S$ excludes $p$, the multiplier $D$ has no prime factor outside $S$, $D\le U^C$, and $Dt+d\asymp DU$ throughout a consecutive interval of length $\asymp U$, then all but $o(U)$ choices have
$$s_p(Dt+d)=\tfrac{p-1}{2}\log_p(DU)+o(\log U)$$
in probability, uniformly in the integer shift. Equivalently, each fixed tolerance in units of $\log U$ has exceptional proportion $o(1)$. To see the extension from the polylogarithmic shifts in Li's Theorem 1.4, translate the parameter interval to $[U,O(U)]$. In Proposition 5.4 the added shift multiplies each one- and two-digit character sum by a factor of absolute value one. The bounds underlying the digit means and covariances in Lemma 5.5 are therefore uniform in the shift. Removing the top and bottom $\epsilon\log_p(DU)$ digits incurs $O_p(\epsilon\log(DU))$ total error by $Dt+d\asymp DU$. Chebyshev's inequality for the remaining positions, followed by a choice of sufficiently small fixed $\epsilon$, proves the form used here. Negative steps are reversed. This invocation needs only a fixed small failure probability on each target, with a common starting threshold. [Li, proof of Proposition 5.4, Lemma 5.5 and Theorem 1.4](https://arxiv.org/html/2606.23661v2#S5)

## 2. Powers of two and three

Put $h=k-1$, $c_*=3h/\log12$, $\lambda_2=2c_*\log2-h$, $\lambda_3=c_*\log3-h$. Both are positive; their sum is $h$. Neither is an integer because $\log3/\log2$ is irrational. Use $\lfloor\lambda_2\rfloor$ coordinates with binary resource 1 and $\lfloor\lambda_3\rfloor$ with ternary resource 1. There remain exactly two coordinates, one with binary resource $\{\lambda_2\}$ and one with ternary resource $\{\lambda_3\}$. Their resources sum to 1. Scale every resource by $1-\eta$ for fixed small $\eta>0$. A coordinate with resulting resource $e$ at $p$ has modulus $D=p^{\lfloor e\log_p X\rfloor}$ and value $Du-1$. The two last coordinates will satisfy the sum constraint. Call their coprime moduli $A$ and $B$, respectively. Then $AB\asymp X^{1-\eta}$.

Choose each of the $k-2$ initial coordinates $a_i$ independently in $[X/(8k),X/(4k)]$ subject to its congruence. Each parameter ranges over $\asymp X^\eta$ consecutive integers. Write $z$ for their sum and $w=m-z$. Let $a$ range over $[X/4,X/3]$ satisfying $a\equiv-1\bmod A$ and $a\equiv w+1\bmod B$. Take $b=w-a$. The Chinese remainder theorem gives $\asymp X^\eta$ consecutive choices on a progression of step $AB$, uniformly in $n$ and $z$, with $a,b\asymp X$. Use the target sieve with $\kappa=\eta/2$ on this progression.

For a working prime $p\le P$ let $T_p=\log_p X$ and $u_p=(p-1)/2$. Each initial coordinate with resource $e$ at $p$ contributes $(1+e)u_p T_p+o(\log X)$ in probability. Indeed its last $eT_p+O(1)$ digits are $p-1$, and its remaining digit sum is the ordinary digit sum of its parameter minus one. At any other prime its mean contribution is $u_pT_p+o(\log X)$ by the fixed-prime progression estimate. These estimates hold on the box of initial coordinates, which is identical for every target.

At $p=2$ put $Q=A=p^J$ and write $w+1=Qd+v$, $0\le v<Q$. Then $a=Qj-1$, $b=Q(d-j)+v$. Their digit sums satisfy the exact equality
$$s_p(a)+s_p(b)=(p-1)J+s_p(j-1)+s_p(d-j)+s_p(v).$$
The middle two variables each run on a progression of step $B$ up to sign, with $\asymp X^\eta$ terms at size $\asymp X/Q$. Their digit sums are normal to error $o(\log X)$ in probability, uniformly in $n,z$. At $p=3$ interchange $a,b$ and use $Q=B$. At the other fixed primes the two full progressions have step $AB$, coprime to $p$, and central size $\asymp X$; both full digit sums are normal in probability.

It remains to control $v$ and $s_p(n)$ on the target side with a power saving. For each fixed tuple of initial coordinates, the two copies of $v$ range over translates of $n$ modulo $A,B$, respectively. The elementary digit estimate bounds by $O(X^{1-\delta})$ the number of targets where either digit sum lies below $u_pJ-\epsilon\log X$. Sum over all tuples. By Markov's inequality only $O(X^{1-\delta})$ targets have more than a quarter of their tuples failing this test. Also discard the $O(X^{1-\delta})$ targets where some $s_p(n)>u_pT_p+\epsilon\log X$, for $p\le P$, and all targets removed by the target sieve. The constants may depend on the finite $P$.

At every remaining target at least half of the initial tuples satisfy all their fixed-prime estimates and both copied-residue bounds, for $X$ sufficiently large. For each such tuple, the pivot estimates and target sieve simultaneously hold on a proportion $1-o(1)$ of its progression, with the fixed error tolerance in units of $\log X$. The digit difference at $p=2,3$ therefore has lower leading coefficient arbitrarily close to
$$\frac{p-1}{2\log p}\big(h+(1-\eta)\lambda_p\big).$$
At $p\ge5$ fixed it is $h(p-1)/(2\log p)$, minimized at $p=5$, where it is $2h/\log5>c_*$. Choose $\eta$ small compared with $c_*-c$ and then choose all digit tolerances small compared with the resulting strict margin. This proves Theorem 1. It also gives $\gg X^{(k-1)\eta}$ ordered representations at these targets, since each of $k-2$ initial coordinates and the last progression has $\asymp X^\eta$ choices. The case $k=2$ uses the one empty initial tuple throughout. Dyadic summation extends the result to $n\le x$.

## 3. Effective constants for two factors

We give a separate proof of Theorem 2. Define
$$e=2C_0\log2-1,\quad h=C_0\log3+2e-2,\quad f=C_0\log5/2+2e-2.$$
Thus $e+h+f=1$, with $e=0.5691287\ldots$, $h=0.3817626\ldots$, $f=0.0491085\ldots$. Let $e',h',f'$ be these numbers times $1-\eta$ with fixed small $\eta>0$. Use $A=2^{\lfloor e'\log_2 X\rfloor}$, $B=3^{\lfloor h'\log_3 X\rfloor}5^{\lfloor f'\log_5 X\rfloor}$. Choose $a=Au-1$, $b=Bv-1$ in intervals of size $\asymp X$ as above. We use the full box $X/4\le a\le X/3$, $X/2\le b\le2X$. It contains all the $\asymp X^\eta$ representations of each target arising by choosing $a$ in the first interval and setting $b=m-a$, for sufficiently large $X$.

For a fixed prime $p$ consider a progression of $\asymp X^t$ consecutive parameters, with coprime step $D\asymp X^{u-t}$ and central values $\asymp X^u$, $0<t\le u$. Its digit sum is at least
$$\frac{p-1}{2}\min(u,2t)\log_p X-\epsilon\log X$$
outside $O(X^{t-\gamma})$ choices, effectively. For a small fixed $s>0$, read the bottom $(t-s)\log_p X$ digits and a top block of length $(\min(u-t,t)-s)_+\log_p X$, rounding down. The bottom block is uniform up to total variation $O(X^{-s})$. For the top block, divide by the appropriate power of $p$ of size $\asymp X^{u-v}$, where $v$ is the selected top length in $\log_p X$ units. A quotient then has at most $O(1+X^{t-v})$ preimages, and ranges through $O(X^v)$ possible values. The ordinary digit estimate bounds the proportion of abnormally small sums there by $O(X^{-\gamma})$ when $v>0$. These blocks are disjoint since $v\le u-t$. Their total length differs from $\min(u,2t)\log_p X$ by $O(s\log X+1)$. Choose $s$ small. This is an elementary fixed-prime version of Li's two-block estimate. [Li, Lemma 4.5](https://arxiv.org/html/2606.23661v2#S4)

Apply this estimate to each whole coordinate at primes not dividing its modulus. When $p^J$ is its modulus's $p$-part, peel off the $J$ copies of $p-1$, then apply the estimate to the high part, at size $X/p^J$ with the same parameter count. The parameter of $a$ ranges over $\asymp X^{1-e'}$ choices. At every odd prime the two blocks may miss $(2e'-1)\log_p X$ digits of $a$ when $e'>1/2$. The parameter of $b$ ranges over $\asymp X^{1-h'-f'}$ choices, with $1-h'-f'>1/2$, so it has no such loss at any fixed prime. Subtract the usual upper digit bound for $n$. As $\eta\downarrow0$, the resulting lower coefficients tend to
$$\frac{1+e}{2\log2},\quad\frac{2+h-2e}{\log3},\quad\frac{2(2+f-2e)}{\log5},\quad\frac{(p-1)(1-e)}{\log p}\quad(p\ge7).$$
The first three equal $C_0$. The last is minimized at $p=7$, where it exceeds $1.32$. Choose $\eta$ and tolerances with a strict margin over $c$. For primes up to the fixed $P$ from the target sieve, the fraction of pairs in the entire box failing any input digit-sum lower bound is $O(X^{-\gamma})$; the fraction of targets failing any target digit-sum upper bound is also $O(X^{-\gamma})$. The box has $O(X^{1+\eta})$ pairs. Since each target has $\gg X^\eta$ candidates, all but $O(X^{1-\gamma})$ targets retain at least half their candidates. Outside the target-sieve exceptions a proportion $1-o(1)$ of their candidates satisfy the remaining prime tests. This proves Theorem 2 with effective constants.

## Acknowledgments

I used OpenAI Codex (GPT-6.2 Astra) to derive the arguments, draft the text, and write and run the verification code.
