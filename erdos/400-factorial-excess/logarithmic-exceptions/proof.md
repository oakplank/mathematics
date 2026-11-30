# A power saving for the 1.361 lower bound in Erdős Problem 400

Jacob Branch (@oakplank) · Research draft, 29 November 2026.

[Read the paper with its proofs and attached checkers (PDF)](power-saving.pdf)

Let $g_2(n)$ be the largest value of $a+b-n$ for positive integers $a,b$ such that $a!b!$ divides $n!$. All logarithms without a subscript are natural.

**Theorem.** There are constants $\delta>0$, $K$ and $X_0$ such that, for every $X\ge X_0$,
$$
 \#\{X\le n\le2X:g_2(n)<1.361\log n\}\le K X^{1-\delta}.
$$
In particular $\liminf_{x\to\infty}\sum_{n\le x}g_2(n)/(x\log x)\ge1.361$. The exact typical and average coefficients are open. The proof does not give a usable starting threshold $X_0$.

Li obtained each coefficient below $3/\log12=1.2072888\ldots$ outside $o(X)$ exceptions and credited Sam Korsky's independent announcement. Our previous two-factor bound was $1.337$ outside $o(X)$ exceptions. Section 1 here strengthens the fixed-prime digit input. Sections 2–3 combine it with a construction in bases two, three and five and a count of the rare inputs at larger primes. Li's Question 9.5 asks for an **effective** power saving at his coefficient for each fixed number of factors. The theorem above gives the power saving for two factors and uses an ineffective theorem. [Erdős #400](https://www.erdosproblems.com/400) · [Li, Theorems 1.1–1.4 and Question 9.5](https://arxiv.org/html/2606.23661v2) · [Previous 1.337 proof](https://github.com/oakplank/mathematics/blob/ba6f9f027e2d3a7cb96df1c4ff6343e95668d9eb/erdos/400-factorial-excess/density-entropy.md)

## 1. A whole block of digits on an arithmetic progression

Write $s_p(y)$ for the sum of the base-$p$ digits of a nonnegative integer $y$. Fix a prime $p$, a finite set $S$ of primes excluding $p$, and $C>0$. Suppose that the positive integer $A\le U^C$ has all its prime factors in $S$. Let $t$ run through $U$ consecutive integers, and let $b$ be any integer for which $At+b$ lies between $c_0 AU$ and $C_0 AU$ throughout the interval, for fixed $0<c_0<C_0$. Put $L=\log_p(AU)$. For every fixed $\epsilon>0$, there is $\delta_0>0$ such that all but $O(U^{1-\delta_0})$ values of $t$ satisfy
$$
 |s_p(At+b)-(p-1)L/2|\le\epsilon(p-1)L .
$$
The constants are uniform in the location of the interval, the shift $b$, and the admissible $A$. We give the proof since an $o(U)$ exception here would lose the stated power saving.

Take $0<\eta<\min(1/10,\epsilon/10)$ and $\sigma=\eta/8$. For any integer $\eta L\le m\le(1-\eta)L$ and any integer $1\le h\le U^\sigma$, write $h=p^v h'$ with $p\nmid h'$, and put $m'=m-v$. We claim
$$
 \left\|h'A/p^{m'}\right\|\ge U^{-1+\sigma}
 \tag{1}
$$
for all sufficiently large $U$. Here $\|z\|$ is the distance to the nearest integer. We have $m'\ge(\eta-\sigma)\log_p U$. If the nearest integer $k$ is zero, the distance is at least $A/p^m\ge A/(AU)^{1-\eta}\ge U^{-1+\eta}$. Otherwise suppose (1) fails and put $x=Ah'$ and $y=p^{m'}k$. At the real place take the two linear forms $x$ and $x-y$. At each prime in $S\cup\{p\}$ take $x$ and $y$. Their product of absolute values over all these places is at most
$$
 (Ah')\,p^{m'}U^{-1+\sigma}\, A^{-1}p^{-m'}
 \le U^{-1+2\sigma}.
$$
This uses $|q|_q=q^{-1}$. On passing to the primitive integer pair, the product is divided by $(g\prod_{q\in S\cup\{p\}}|g|_q)^2\ge1$, where $g=\gcd(x,y)$. Under the supposed failure, $|y|\le |x|+p^m U^{-1+\sigma}\le U^{C+2}$ for large $U$. The same bound holds for $x$. The product is therefore at most a fixed negative power of the height of the primitive pair. The $S$-adic Subspace Theorem puts all these pairs on finitely many rational lines. On any fixed line with both coordinates nonzero, $v_p(y/x)$ is fixed. Here $v_p(x)=0$ and $v_p(y)\ge m'\to\infty$. This proves (1). This argument uses the same finite-subspace principle as Li's frequency estimates, allowing a single frequency as large as a power of $U$. [Schlickewei's Subspace Theorem, statement and ineffectivity](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf) · [Li, §5](https://arxiv.org/html/2606.23661v2#S5)

Apply the Erdős–Turán discrepancy inequality with frequencies up to $\lfloor U^\sigma\rfloor$ to the fractional parts of $(At+b)/p^m$. The normalized geometric sum at each frequency is at most $1/(2U\|hA/p^m\|)\ll U^{-\sigma}$. The discrepancy over intervals is $O(U^{-\sigma}\log U)=O(U^{-\sigma/2})$, uniformly in the shift.

Choose $0<\lambda<\min(\sigma/4,\epsilon/10)$ and put $B=\lfloor\lambda\log_p U\rfloor$. The $B$ consecutive digits just below position $m$ are encoded by which interval $[j/p^B,(j+1)/p^B)$ contains that fractional part. The total variation distance of their joint law from $B$ independent uniform base-$p$ digits is $O(p^B U^{-\sigma/2})$. Hoeffding's inequality shows that the sum of the $B$ digits differs from $(p-1)B/2$ by more than $(\epsilon/3)(p-1)B$ on at most a fraction $O(U^{-\delta_1})$ for a fixed $\delta_1>0$. Tile the central positions with complete disjoint blocks of length $B$, starting from the upper end. There are at most $(C+1)\log_p U/B=O(1)$ blocks. At most $2\eta L+B+O(1)$ digit positions remain, accounting also for $At+b\asymp AU$. Their total possible deviation, added to the allowed block deviations, is below $\epsilon(p-1)L$ for large $U$. A union bound proves the lemma. No independence between two different blocks was needed.

## 2. Reserving a whole interval of small-prime solutions

Fix $X$ large. Set $r=\lceil1.361\log(2X)\rceil$, $\kappa=10^{-6}$, and $T=\lceil X^\kappa\rceil$. We use the two translated digit splits, the parameter box, and the complement identities proved in the companion note. Its numerical margins are strict. For $p=2,3,5$ the lower coefficients for $s_p(a_0)+s_p(b_0)-s_p(n)$ in units of $\log X$ exceed, respectively, $1.36143,1.36144,1.36150$. For each other fixed prime $p$ the coefficient before losses is $(p-1)/(2\log p)$. [Two digit splits, parameter box and coefficient calculation](translated-density.md)

Make two changes in that construction. First use the target $n+2T$ in its linear representation equation, so that $a_0+b_0=n+r+2T$. Keep the digit subtraction $s_p(n)$ at the original target. Second, use fixed positive tolerances in every digit estimate. We explain why every failed estimate now costs a negative power of $X$.

* Each of the binary/ternary and binary/quinary digit splits starts with a set of words of size $p^{K-o(K)}$ in a uniform $K$-digit cube, where $K$ is a fixed positive multiple of $\log X$ up to $O(1)$. Its Hamming distance function has bounded differences one and mean $o(K)$, by the estimate in the companion note. For every fixed $\zeta>0$, the probability of distance greater than $\zeta K$ is consequently at most $\exp(-c_\zeta K)$ for all sufficiently large $K$. The cost to repair each changed digit is bounded by a constant depending on the fixed word length. Fix the word length first and then take $\zeta$ small. Conditioning the uniform cube on the required interval costs at most a factor two.
* Conditional on the translated residue modulo $5^K$, the short ternary remainder is uniform on an interval of length $W$, with all its values in $[0,3W)$. A complete cube of size between $3W$ and $9W$ majorizes its probability by at most a constant times the full-cube probability. Hoeffding therefore gives a negative power of $W$, hence of $X$, for any fixed tolerance.
* After conditioning on the corrections, each high part and each unconditioned factorial argument at a fixed prime $p$ is a shifted progression as in §1. The argument has size comparable to its multiplier times the parameter length. At base two the high-part multiplier is one, at base three it is a power of five, and at base five it is a power of three. The other-coordinate multipliers are supported on the remaining primes among two, three and five. For $p\ge7$ both multipliers are units at $p$. Since the parameter lengths are $\asymp X^{0.00002}$ and $\asymp X^{0.00003}$, a fixed $C$ suffices in §1. Independently, the ordinary digit upper bound on $s_p(n)$ fails at $O(X^{1-\delta_p})$ inputs by the full-cube estimate.

For clarity, the representation count survives the change of target. In the notation $A,S,F,J,i,h,j,d$ of the companion note, $Ai\in[X/4,X/2)$, $0\le h<F$, $d$ runs through an interval of length $SJ$, and
$$d=Ai+S(Fj+h)-(n+2T)-r-2.$$
For each $i,h,n$ there are $J/F+O(1)$ pairs $j,d$. All such $j$ have $SFj\in[X/3,2X]$ because $T,d,SF=o(X)$. In fact $SFj=n-Ai+o(X)$ lies between $X/2-o(X)$ and $7X/4+o(X)$. In the full independent parameter box $i,j$ have lengths $U,V$ respectively. Its size is $UVF SJ$, while each target has at least $UF(J/F+O(1))$ representatives. The ratio of the two counts is $O(VSF)=O(X)$. Removing a fraction $O(X^{-\delta_2})$ of the box therefore eliminates every representative at at most $O(X^{1-\delta_2})$ targets. This argument is applied after discarding the ordinary exceptional $n$ separately. The number of primes $p\le P$ is fixed before $X$ tends to infinity.

For every remaining $n$ choose one successful pair $a_0,b_0$. For each integer $0\le u\le2T$ set $a=a_0-u,\ b=b_0-(2T-u)$. Both are positive for large $X$ and $a+b=n+r$. Subadditivity $s_p(x+y)\le s_p(x)+s_p(y)$ gives
$$
 s_p(a)+s_p(b)\ge s_p(a_0)+s_p(b_0)
       -2(p-1)(\kappa\log_p X+O_p(1)).
$$
For $p=2,3,5$ this cost fits within the strict margins above. For every $p\ge7$, the normalized margin before this cost is $1/2-1.361\log p/(p-1)\ge1/2-1.361\log7/6>0.058$. Fix $\kappa$ as above, take the fixed $P$ supplied by §3, then take all finite-prime digit tolerances sufficiently small. We obtain
$$
 s_p(a)+s_p(b)-s_p(n)\ge r\qquad(p\le P)
$$
**throughout** the interval of $2T+1$ downward shifts.

## 3. Finishing the divisibility test

The companion sieve proves the following uniform assertion. For $r=O(\log X)$ fixed within the dyadic interval and any fixed $\kappa>0$, there are $P$ and $\delta_3>0$ such that outside $O(X^{1-\delta_3})$ targets, every interval of at least $X^\kappa$ consecutive admissible values of $a$ contains a split satisfying
$$
 v_p\binom{n+r}{a}\ \ge\ v_p\big((n+1)\cdots(n+r)\big) \qquad(p>P).
$$
The sieve counts targets with exceptional base-$p$ digits and forces borrows on the remaining targets. Its exceptional set is independent of the interval's location. [Carry-count proof and controls](target-sieve.md)

Apply it to the interval in §2. For the chosen $a$, let $b=n+r-a$. At primes $p\le P$, Legendre's formula gives $v_p(n!)-v_p(a!)-v_p(b!)=(s_p(a)+s_p(b)-s_p(n)-r)/(p-1)\ge0$. For $p>P$ the same difference is exactly $v_p\binom{n+r}{a}-v_p((n+1)\cdots(n+r))\ge0$. Hence $a!b!\mid n!$ and $g_2(n)\ge r\ge1.361\log n$. Take the minimum of the finitely many positive saving exponents. Summing the dyadic bounds gives the corresponding estimate up to $x$; the summatory conclusion follows from $\sum_{n\le x}\log n\sim x\log x$ and $g_2(n)\ge0$.

## Verification

The finite scripts check the entropy margins with rational intervals, the counts before and after the translation, downward shifts at every fixed prime tested, the link between digit blocks and fractional parts, and the carry tests against integer factorials. The power saving itself follows from the proof. A separate construction gives a power saving at each of Li's coefficients for every fixed number of factors, and an effective lower coefficient for two factors. [Checks, commands and outputs](verification.md) · [General number of factors](exceptions.md)

## Acknowledgments

I used OpenAI Codex (GPT-6.2 Astra) to derive the arguments, draft the text, and write and run the verification code.
