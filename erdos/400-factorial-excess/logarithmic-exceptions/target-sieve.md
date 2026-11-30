# Carry counts on intervals of possible factorial splits

Jacob Branch (@oakplank) · Research draft, 29 November 2026.

Fix $C>0$ and $0<\kappa<1$. Put $L=\log X$, let the integer $r$ satisfy $1\le r\le C L$, and write $m=n+r$, $W=(n+1)\cdots(n+r)$. Use one value of $r$ throughout each interval $X<n\le2X$.

**Target sieve.** There are effective constants $P=P(C,\kappa)$ and $\delta=\delta(C,\kappa)>0$ and a set of $O_{C,\kappa}(X^{1-\delta})$ exceptional targets in this interval with the following property. At every other target, on **every** arithmetic progression of at least $X^\kappa$ distinct integers $1\le a<m$ whose step has no prime factor above $P$, a proportion $1-o_{C,\kappa}(1)$ of the choices satisfy

$$v_p\binom ma\ge v_p(W)\qquad (p>P).$$

The bound for the proportion is uniform in the progression. In particular the conclusion holds in every ordinary interval of $X^\kappa$ choices, regardless of its position. It applies to one coordinate of a multinomial because $\binom ma$ divides every multinomial with total $m$ and one coordinate $a$.

**Rising product.** Let $H=\max_{0\le i<r}v_p(m-i)$ and choose a maximizing $i$. At each level $j\le H$ the product has at most $r/p^j+1$ multiples of $p^j$; higher levels contribute zero. Hence $v_p(W)\le r/(p-1)+H$. Kummer's theorem in subtraction form counts precisely those levels $j\ge1$ where $a\bmod p^j>m\bmod p^j$.

**Medium primes.** Take $P<p\le Y=L^5$, $\theta=1/20$,
$$t=\lfloor(\kappa/2)\log_p X\rfloor,\quad d=\lfloor t/2\rfloor,\quad J=\lceil12\log_p L\rceil.$$
Uniformly $t\gg_\kappa L/\log L$, $J<d$ for large $X$. Exclude these two types of targets.

* If $H>d$, one of the $r$ integers $m-i$ is a multiple of $p^{d+1}$. There are at most $r(X/p^{d+1}+1)$ targets, where $p^{d+1}\ge X^{\kappa/4}/p$. Summing over $p\le Y$ costs a power of $\log X$.
* Look at the $t-d$ base-$p$ digits of $m$ in positions $d,\ldots,t-1$. Call a digit favorable when at least $\lceil p^{1-\theta}\rceil$ digits are larger. Under uniform residues modulo $p^t$, each digit is unfavorable with probability at most $2p^{-\theta}$, independently. The probability that fewer than half are favorable is at most $2^{t-d}(2p^{-\theta})^{(t-d)/2}\le p^{-\theta(t-d)/4}$ for sufficiently large fixed $P$. Each residue occurs at most $X/p^t+1$ times on the target interval. Since $p^t\le X^{\kappa/2}$, this bound counts at most $2X p^{-\theta(t-d)/4}$ targets. Its sum over $p\le Y$ is $O(X^{1-\delta})$, for instance for any fixed $0<\delta<\theta\kappa/16$.

Fix a remaining target and choose $a$ uniformly on any permitted progression of length $U\ge X^\kappa$. Its residue modulo $p^t$ has total variation distance at most $p^t/U\le X^{-\kappa/2}$ from uniform. For uniform residues and $H\ge J$, the event $a\bmod p^J>i$ fails with probability at most $r/p^J\le C L^{-11}$. On this event of success, $m\bmod p^j=i$ for $J\le j\le H$, since $i<r<p^J$. This supplies at least $H-J$ low borrows. When $H<J$ the same lower bound is automatic.

There are at least $(t-d)/2\ge t/4$ favorable positions above the low borrows. At each such position the digit of $a$ exceeds the digit of $m$ with probability at least $p^{-\theta}$. Each strict digit inequality supplies a borrow at the next level. These events are independent under uniform residues. A Chernoff bound gives at least $tp^{-\theta}/8$ such borrows except on a set of probability $\exp(-tp^{-\theta}/32)$.

Choose $P$ so that $tp^{-\theta}/16\ge r/(p-1)$ for all $p>P$ and sufficiently large $X$. This follows from $t\ge(\kappa/3)L/\log p$ on the range and $(p-1)/(p^\theta\log p)\to\infty$. Uniformly on $p\le Y$, $tp^{-\theta}/16\gg_\kappa L^{3/4}/\log L\ge J$ eventually. The high and low borrows occur at disjoint levels since $H\le d$. Their total covers $v_p(W)$. Summing the error probabilities $X^{-\kappa/2}+C L^{-11}+\exp(-tp^{-\theta}/32)$ over at most $L^5$ primes gives $o(1)$.

**Large primes.** A prime $p>Y>r$ dividing $W$ divides exactly one factor $m-i$, $0\le i<r$. Whenever $a\bmod p\ge r$, all levels through $v_p(m-i)$ give borrows. Since the progression step is a unit at $p$, at most a fraction $r(1/p+1/U)$ fails this sufficient test. The number of prime divisors of $W$ is at most $\log_2 W=O_C(rL)$. The sum of the bad fractions is $O_C(r^2 L(Y^{-1}+X^{-\kappa}))=o(1)$. This proves the claim.

The sieve uses Legendre's valuation identity and Kummer's carry criterion. Eric Li's work uses a medium-prime carry estimate and a large-prime sieve for factorial excess. Here the severe digit restrictions are counted on the target $n$, giving a power saving even at growing primes. A uniform conditional estimate on each progression suffices for existence. [Li, §§3, 8.5 and 9](https://arxiv.org/html/2606.23661v2)

**Finite checks.** Run `python check_target_sieve.py`. The script compares the certificates with exact integer binomial coefficients at small sizes and with factorial valuations on larger inputs with a prescribed high prime power. It checks nonconsecutive and translated progressions and includes examples where the sufficient large-prime test fails. These tests cover arithmetic used in the proof. The bounds as $X$ tends to infinity follow from the estimates above. [Script](check_target_sieve.py) · [Observed output](checks.txt)

## Acknowledgments

I used OpenAI Codex (GPT-6.2 Astra) to derive the arguments, draft the text, and write and run the verification code.
