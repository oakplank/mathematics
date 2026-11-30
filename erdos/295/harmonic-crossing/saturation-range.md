# A uniform finite exclusion for the first harmonic crossing

Jacob Branch (@oakplank) · November 2026

Let $h(N)$ be the first length for which the consecutive fractions starting at $1/N$ sum to at least one. Let $k(N)$ be the shortest length that gives one exactly, with distinct denominators at least $N$. Then

$$k(N)\ge h(N)+1\qquad (4\le N\le 2^{10^{1000}-3}).$$

The only positive cutoffs through this upper limit that attain $h(N)$ are $1,2,3$. This finite certificate makes the necessary conditions in the [saturation argument](proof.md) effective. The range covers every integer between the endpoints. The result does not settle the asymptotic question in [Erdős #295](https://www.erdosproblems.com/295).

## A large last denominator

Write $M=N+h(N)-1$. We have $M>2N-1$ because the $N$ terms from $N$ through $2N-1$ sum to less than one. Suppose $k=h$. The loss against $[N,M]$ is less than $1/M$. If $t$ terms are omitted, the distinct omissions cost at least $t(t-1)/(2M^2)$, so $t\le1+\sqrt{2M}$. At most one insertion exceeds $3M$ since each costs more than $2/(3M)$. These estimates follow by writing the loss as the sum of $1/h-1/M$ over omissions and $1/M-1/f$ over insertions.

Put $s=\lfloor M/2\rfloor$ and $\theta(t)=\sum_{p\le t}\log p$. The inequality $\theta(k)\le 2k\log 2$ follows by induction. For $k=2v$, the primes in $(v,2v]$ divide $\binom{2v}{v}\le2^{2v}$. For $k=2v+1$ with $v\ge1$, use $(v+1,2v+1]$ and $\binom{2v+1}{v}\le2^{2v}$. In $\binom{2s}{s}$, primes at most $\sqrt{2s}$ each contribute at most $\log(2s)$, primes in $(\sqrt{2s},2s/3]$ have exponent at most one, and those in $(2s/3,s]$ have exponent zero. Since $\binom{2s}{s}\ge 2^{2s}/(2s+1)$,

$$\theta(2s)-\theta(s)\ge (2s/3)\log2-\sqrt{2s}\log(2s)-\log(2s+1).$$

Every prime in $(s,2s]$ is greater than $M/2$, occurs just once in $[N,M]$, and belongs to that interval. Omissions and insertions at most $3M$ can affect at most $2t$ of these primes because $(M/2)^2>3M$. Each remaining prime must divide another denominator in a sum equal to one. The only possible denominator is the unique insertion $y>3M$. The last displayed bound minus $2(1+\sqrt{2M})\log M$ exceeds $M/10$ for $M\ge10^6$. For example, after division by $M$, each of the error bounds $\log M/\sqrt M$, $\log(M+1)/M$, and $(1/M+\sqrt{2/M})\log M$ decreases in this range, and $(2s/3M)\log2\ge (1-10^{-6})\log(2)/3$. Thus $y>\exp(M/10)>M^{10}$.

Put $n=2N-1$, $m=2M-1$ and $S=\sum_{r=N}^{M-1}1/r$. Removing $1/y$ leaves $h-1$ fractions, so $1-1/y\le S<1$. In particular $0<1-S<n^{-10}$ when $N\ge10^6$.

## Cutoffs through one million

At any $N\ge2$, removing the largest term denominator $y$ gives the unconditional ceiling $y\le1/(1-S)$ whenever $k=h$. This makes a search finite. Let $C$ be an integer upper bound for $y$ and $\Delta=\sum_{d=N}^M 1/d-1$. For $M\ge16$ use the prime-support test just proved with the actual prime count and the sharper edit bound $t(t-1)\le2M^2\Delta$. If at least $b>0$ primes survive the $2t$ edits, $y>(M/2)^b$.

For $M\ge16$ and $C<(M/2)^4$, there is a second exclusion. Assign each prime $p\in(M/2,M]$ the loss

$$w_p=\min\{1/p-1/M,\quad 1/M-1/(2p),\quad 1/(4M)\}.$$

Every representation of length $h$ must satisfy $\sum_p w_p\le\Delta$. An omitted prime contributes at least $w_p$ directly to the loss. A retained prime must divide an inserted denominator $f$. Assign that prime to one such insertion. If $f$ receives one prime, then $f\ge2p$ and covers its charge. If $f$ receives more than one, then $f>(M/2)^2\ge4M$, so its loss exceeds $3/(4M)$. It receives at most three since $f\le C<(M/2)^4$. This covers all charges.

The [lower-range checker](check_saturation_small.py) computes with $Q=2^{160}$. It encloses every $1/i$ between $\lfloor Q/i\rfloor/Q$ and $(1+\lfloor Q/i\rfloor)/Q$. It checks the two sides of the harmonic crossing, rounds the upper bound on $\Delta$ upward, the denominator ceiling upward relative to the exact integer ceiling, and each prime loss downward. The two tests exclude 999,724 and 266 cutoffs, respectively, among $2\le N\le10^6$. The remaining nine searches multiply the permitted reciprocals by their least common multiple. At each branch the sum of the largest remaining terms bounds what the branch can reach, and the gcd of the available weights must divide the residual target. The searches visit at most 5,509 nodes each. They find exactly $(2,3,6)$ at $N=2$ and $(3,4,5,6,20)$ at $N=3$ as first witnesses. At $N=1$ the singleton $(1)$ suffices.

```text
py -3 erdos/295/harmonic-crossing/check_saturation_small.py
999724 exclusions by prime support, 266 by weighted loss, 9 exact searches
```

## Effective conditions for the two convergents

Write $a=(e-e^{-1})/6$ and $B=1/a$. Then

$$\left|n^2(m/n-e)-a\right|\le 100/n^2. \tag{1}$$

To check the constant, expand $\log((2r+1)/(2r-1))=2\operatorname{atanh}(1/(2r))$. After subtracting $1/r$ the first term is $1/(12r^3)$. The difference from $( (2r-1)^{-2}-(2r+1)^{-2})/6=(1-1/(4r^2))^{-2}/(12r^3)$ has absolute value at most $r^{-5}$ for $r\ge2$, by the geometric-series bound on both remainders. Sum over $r\ge N$ to bound the total error by $N^{-5}+1/(4N^4)\le 8/n^4$. Hence $x=\log(m/(en))$ satisfies $|x-(n^{-2}-m^{-2})/6|\le9/n^4$. In particular $|x|\le n^{-2}$. Use $|e^x-1-x|\le x^2$ and $|e^{-2x}-1|\le3|x|$ in this range to obtain (1).

By (1), $m/n$ reduces to an upper convergent $p_r/q_r$ of $e$. Its index $r$ is odd. Write $g=\gcd(m,n)$, so $g$ is odd and $n=gq_r$. For $\lambda_r=q_r^2(p_r/q_r-e)>0$, (1) becomes $|g^2\lambda_r-a|\le100/n^2$. Euler's continued fraction and the standard error identity give $\lambda_r^{-1}=[a_{r+1};a_{r+2},\ldots]+[0;a_r,\ldots,a_1]$, with $a_{3j-1}=2j$ and other noninitial digits one. At $r=3j-1$ the sum is at most $2+1/(2j)$, and at $r=3j$ it is at most $2+1/(2j+2)$. The first case with $j=1$ has even index. All other such bounds are at most $9/4$, impossible since $a<0.4$ and $g\ge1$. Thus $r=3j-2$ with $j$ odd. At $j=1$ the fraction is $3/1$, and (1) excludes $m/n=3$ for $n\ge10^6$.

For $j\ge3$,

$$\lambda_r^{-1}=2j+1+\frac1{4V_++2}+\frac1{4V_-+2},\quad 2j+2\le V_+\le2j+3,\quad 2j-2\le V_-\le2j-1.$$

Indeed the two tails after $2j$ have the form $[0;1,1,V]=1/2+1/(4V+2)$. The denominator recurrence gives $q_r\ge2^{j-1}$. For $j\le20$, the lower bound on $N$ implies $j^2/n^2<10^{-8}$. For $j\ge21$ use $(j/2^{j-1})^2<10^{-8}$. Multiplying (1) in its $g^2\lambda_r$ form by $\lambda_r^{-1}/a<10j$ shows

$$|Bg^2-\lambda_r^{-1}|\le 10^{-5}/j.$$

The displayed intervals for $V_\pm$ therefore give $1/(8j)<Bg^2-(2j+1)<1/(3j)$. Since $0.38<a<0.4$ and $j\ge3$, we also have $3j/4<g^2\le j$. Write $L=10^{1000}$. Our upper bound on $N$ implies $2^{j-1}\le n<2^{L-2}$, so $g^2\le j\le L$.

## The integer certificate

Choose a rational $B_0$ satisfying $B-1/(100L^2)< B_0<B$. The last inequalities imply

$$1/16<g^4\bigl(B_0-(2j+1)/g^2\bigr)<3/8. \tag{2}$$

Legendre's criterion makes $(2j+1)/g^2$ in lowest terms a convergent $u/v$ of $B_0$. Its denominator obeys $v\le L$. For each such convergent write $g^2=dv$ and $2j+1=du$. Equation (2) then bounds $d$ in an explicit integer interval obtained by square roots. Enumerate the interval, check that $dv$ is an odd square, that $du\equiv3\pmod4$ and that $3\le(du-1)/2\le L$. No pair passes.

The [exact checker](check_saturation_range.py) bounds $e$ between two factorial-series rationals and applies $t\mapsto6t/(t^2-1)$ to both. It verifies the enclosure width, uses integer Euclidean division for the convergents and takes integer square roots. Three synthetic positive controls, including a common factor of nine, match an independent direct enumeration. Run from the repository root.

```text
py -3 erdos/295/harmonic-crossing/check_saturation_range.py
3 positive controls matched brute force; j <= 10^1000: 1880 convergents, 721 multipliers, 0 admissible squares
```

Beyond the verified range, the present proof has no theorem excluding an odd square multiple of a convergent denominator satisfying (2). Even a proof of this exclusion for every $N$ would settle only the case $k(N)=h(N)$.

## Acknowledgments

I used OpenAI Codex (GPT-6.2 Astra) to derive the argument, draft the paper, and write and run the certificate checker.
