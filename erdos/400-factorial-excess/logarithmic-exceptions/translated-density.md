# A density-one factorial-excess coefficient of 1.361

Jacob Branch (@oakplank) · Research draft, 29 November 2026.

For a set of positive integers of natural density one, there are positive integers $a,b$ such that

$$a!b!\mid n!,\qquad a+b-n\ge1.361\log n.$$

All logarithms without a subscript are natural. In particular the lower limit of $\sum_{n\le x}g_2(n)/(x\log x)$ is at least $1.361$. Li's Theorem 1.1 gives every coefficient below $3/\log12=1.2072888\ldots$, and credits Sam Korsky with an independent announcement. Our preceding note gives $1.337$. We improve the latter coefficient by averaging the residue of a ternary arithmetic progression modulo a power of five. That average turns the five-adic constraint into a second digit-splitting problem. This is a lower bound. The typical coefficient remains undetermined. [Li, Theorems 1.1 and 1.4](https://arxiv.org/html/2606.23661v2#S1) · [Previous density proof and comparison](https://github.com/oakplank/mathematics/blob/ba6f9f027e2d3a7cb96df1c4ff6343e95668d9eb/erdos/400-factorial-excess/density-entropy.md)

## A digit split on the residues modulo $5^K$

Write $s_p(x)$ for the base-$p$ digit sum of a nonnegative integer. Let $F=5^K$, with $K\to\infty$, and let $z$ be uniformly distributed modulo $F$. Given $z$, one can choose $0\le e,g<F$ with

$$g+e\equiv z\pmod F,\qquad
s_2(e)\le(\tau+o(1))\log_2 F,\qquad s_5(g)\le(\nu+o(1))\log_5 F$$

in probability, where $\tau=0.09315$ and $\nu=0.44636$. Here and below a bound in probability permits every fixed positive tolerance in its coefficient, with probability tending to one.

Use binary digit frequencies $(0.90685,0.09315)$ and quinary frequencies $(0.68610,0.21683,0.06854,0.02167,0.00686)$. Their mean digits are $\tau,\nu$. If $H(\pi)=-\sum\pi_i\log\pi_i$, their normalized entropies $H(\pi_2)/\log2+H(\pi_5)/\log5$ sum to more than $1.00041$. Fix a sufficiently large word length $B$ divisible by all frequency denominators. In each base allow every length-$B$ word with the indicated counts. In base five require the least significant digit of each word to be one. By the multinomial formula and Stirling's estimate, the sum of $\log(\#\mathrm{words})/(B\log p)$ still exceeds one. Concatenating words gives a homogeneous self-similar digit set in each base.

Take as many complete words as fit below $F$ in each base, and add their integer values. Modulo $F$, the set $S_F$ of resulting residues has size $F^{1-o(1)}$. Here are the details of the projection input. The uniform word measures have $L^2$ dimensions $\log(\#\mathrm{words})/(B\log p)$. The logarithms of $2^{-B}$ and $5^{-B}$ have irrational ratio, and distinct depth-$j$ cylinder translations in base $p$ are separated by at least $p^{-Bj}$. Shmerkin's theorem gives full $L^2$ dimension for the convolution. The estimate on mesh collisions is uniform when the relative dilation stays in a fixed compact subinterval of $(0,\infty)$. This is the uniform phase conclusion of Theorem 1.11 applied to the rotation model in Lemma 7.1, as in the proof of Theorem 7.2. A bounded number of initial word contractions relates any such compact interval to the fundamental phase interval. The two truncated value ranges are between $c_B F$ and $F$, so the ratio of their ranges is in such a compact interval. After normalization, truncation moves every infinite sum by $O_B(1/F)$. Cauchy–Schwarz therefore gives at least $F^{1-o(1)}$ distinct integer sums. Since they belong to $[0,2F)$, reduction modulo $F$ identifies at most two of them per residue. [Shmerkin, Theorem 1.11, Lemma 7.1 and Theorem 7.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v189-n2-p01-s.pdf)

The Hamming distance from a uniform $K$-digit quinary string to $S_F$ is $o(K)$ in probability. In fact this distance is 1-Lipschitz under a change of one digit and vanishes with probability $5^{-o(K)}$. The bounded-differences inequality gives $\Pr(D=0)\le\exp(-2(\mathbb E D)^2/K)$ and hence $\mathbb E D=o(K)$. Choose a nearest $s$ and a represented pair $g_0,e$ for $s$. Add $z-s$ to $g_0$ modulo $5^K$. The signed difference splits as $P-N$, with at most $D$ nonzero digit positions in total and digit values at most four. When subtracting $N$ in base five, an incoming borrow stops at any unchanged word-end digit one. Thus every outgoing borrow is within $2B+1$ digit positions of some nonzero digit of $N$, even in the padded leading positions. The modulo operation discards any final borrow. The subtraction increases digit sum by at most $O_B(D)$. Adding $P$ modulo $5^K$ increases it by at most $4D$. The new $g$ and unchanged $e$ have the claimed costs. Break all ties in integer order. This gives a function of $z$ on all residues.

## Constructing the two factorials

Fix $n\in[X,2X]$ and set $r=\lceil1.361\log(2X)\rceil$. We use

$$\ell=0.99998,\qquad t=0.99999,\qquad m=0.87687,\qquad k=0.12310,\qquad w_0=0.12312.$$

Put $A=2^{\lfloor\ell\log_2 X\rfloor}$, $S=3^{\lfloor m\log_3 X\rfloor}$, $F=5^{\lfloor k\log_5 X\rfloor}$. Let $W$ be the largest power of two below or equal to $X^{w_0}$, and $M$ the least power of two such that $MW\ge S$. Thus $S\le MW<2S$. Write $J=\lfloor X^{t}/S\rfloor$. First take independent uniform choices of the integers

$$
Ai\in[X/4,X/2),\quad SFj\in[X/3,2X],\quad 0\le h<F,\quad
J\le v<2J,\quad W(M+2)\le D<W(M+2)+S .
$$

Then $d=Sv+D$ is uniform on one interval of $SJ\asymp X^t$ consecutive integers. For any of our chosen $i,h$, the condition

$$d=Ai+S(Fj+h)-n-r-2$$

has $J/F+O(1)$ solutions in $j,d$. It is just a count in one arithmetic progression of step $SF$. The resulting $j$ automatically satisfy the prescribed interval for $SFj$. Since $t-m-k=0.00002>0$, the relative error tends to zero uniformly in $n,i,h$.

Write $D=W(M+2+u)+s$, $0\le s<W$. For the moment enlarge its interval to the full interval of length $MW$, so $u,s$ are independent uniform digits in $[0,M)$ and $[0,W)$. Returning to the interval of length $S$ multiplies any error probability by at most two. The earlier binary/ternary digit split, applied on this scale, gives

$$D=E+F_0+R,\qquad s_2(E)\le(q+o(1))\log_2 M,\qquad
s_3(F_0)\le(\mu+o(1))\log_3 M,$$

where $E,F_0\ge0$ depend only on $u$ and have size $O(MW)$, and $R$, given $u$, is uniform on an interval of $W$ consecutive integers in $[W,3W)$. Use binary frequencies $(0.94050,0.05950)$, and ternary frequencies $(0.72150,0.21464,0.06386)$. Their normalized entropies sum to more than $1.00038$. Thus the same word-projection and bounded-differences proof applies, with $q=0.05950,\ \mu=0.34236$. The high ternary contribution is a multiple of a power of three comparable to $W$, so its digit cost involves $\log_3 M$. The proof of the quoted split and of the conditional uniformity of $R$ is given in the earlier note. [Binary/ternary split, “Lifting the cell count to almost every target”](https://github.com/oakplank/mathematics/blob/ba6f9f027e2d3a7cb96df1c4ff6343e95668d9eb/erdos/400-factorial-excess/density-entropy.md)

Take $F_h=Sv+F_0$. This places all digits above the ternary modulus $S$ into the ternary correction, so the binary digit charge also stops at scale $S$. For fixed $u,v$, the two variables $R$ and $z=(F_h+R-Sh)\bmod F$ are independent in the enlarged box, and $z$ is uniform. Indeed, after fixing any value of $R$, multiplication by $S$ permutes the residues of the independent uniform $h$. Apply the binary/quinary digit split to $z$ and put

$$e'=E+e,\qquad f'=F_h+R-e,\qquad a=Ai-1-e',\quad b=S(Fj+h)-1-f'.$$

Then $e'+f'=d$ throughout the box, $a+b=n+r$ for each representative of $n$, and $(f'-Sh)\bmod F=g$. Since $F=o(W)$, the difference $R-e$ is positive. Given $u,v,z$, it is uniform on $W$ consecutive integers in $[0,3W)$. Its ternary digit cost is at most $(1+o(1))\log_3 W$ in probability. Compare with the uniform ternary strings of length $\lceil\log_3(3W)\rceil$, whose support has size $O(W)$. This use of the random translate is essential. Conditioning on $h$ instead of $z$ would leave $e$ correlated with $R$. Both digit splits, this last estimate and their simultaneous validity survive the restriction back to $S$ target values for $D$.

## Checking the prime budgets

Legendre's identity reduces $a!b!\mid n!$ to $s_p(a)+s_p(b)-s_p(n)\ge r$ for every prime. Condition on $d,h$; these fix all the corrections. Write $A=2^L,S=3^H,F=5^K$. We have $0\le e'=O(S)<A,\ f'=O(X^t)=o(X)$ and $f'-Sh\equiv g\bmod F$. Digit complementation gives

$$
\begin{aligned}
s_2(a)&=L-s_2(e')+s_2(i-1),\\
s_3(b)&=2H-s_3(f'\bmod S)+s_3(Fj+h-1-\lfloor f'/S\rfloor),\\
s_5(b)&=4K-s_5(g)+s_5\big(Sj+(Sh-f'+g)/F-1\big).
\end{aligned}
$$

Here $s_2(e')\le s_2(E)+s_2(e)$ and $s_3(f'\bmod S)\le s_3(F_0)+s_3(R-e)$. The shift-uniform consequence of Li's Proposition 5.4 used in the prior proof gives the usual digit sums of all three high parts, and of the other argument at each prime. Each high part has size comparable to $X/A,\ X/S,\ X/F$ respectively, its multiplier $1,F,S$ is prime to the base, and its interval length is a fixed positive power of $X$. The argument also applies to both variables at each fixed $p\ge7$. Outside $o(X)$ exceptional targets, $s_p(n)\le ((p-1)/2+o(1))\log_p X$ for each of these finitely many primes. [Shift-uniform estimate (4) and hypotheses](https://github.com/oakplank/mathematics/blob/ba6f9f027e2d3a7cb96df1c4ff6343e95668d9eb/erdos/400-factorial-excess/density-improvement.md) · [Li, Proposition 5.4 and Lemma 5.5](https://arxiv.org/html/2606.23661v2#S5)

Consequently the lower coefficients of $\log X$ for the digit differences in probability, before arbitrarily small losses, are

$$
\begin{aligned}
C_2&=\big((1+\ell)/2-q(m-w_0)-\tau k\big)/\log2>1.36143,\\
C_3&=\big(1+m-\mu(m-w_0)-w_0\big)/\log3>1.36144,\\
C_5&=\big(2(1+k)-\nu k\big)/\log5>1.36150.
\end{aligned}
$$

The other fixed primes give $(p-1)/(2\log p)\ge3/\log7>1.54$. For primes greater than a sufficiently large fixed $P$, the two independent interval variables $i,j$ conditional on $h,d$ have lengths comparable to $X^{0.00002},X^{0.00003}$. Their multipliers have no prime factor above five. The medium- and large-prime sieve from the prior paper therefore applies. In detail, take $P<p\le(\log X)^4$ and depth $a_p=\lfloor 0.000001\log_p X\rfloor$. Reduction modulo $p^{a_p}$ gives two independent uniform strings up to total-variation error $O(X^{-0.000019})$. A Chernoff estimate gives $a_p/3$ direct carries outside $O(e^{-c a_p})$. With $m'=a+b$, the maximum valuation among $m',\ldots,m'-r+1$ exceeds $a_p/10$ with probability at most $r(p^{-\lfloor a_p/10\rfloor-1}+O(X^{-0.00003}))$. These errors sum to $o(1)$. Choose $P$ so that $r/(p-1)<a_p/6$ uniformly here for large $X$. Kummer's formula gives divisibility because the valuation of that product is at most $r/(p-1)$ plus the maximum valuation. For $p>(\log X)^4$, failure implies that both $a,b$ have residue below $r$ modulo $p$. After fixing $a$, there are $O(r\log X)$ candidate primes, and the conditional probability is $O(r^2\log X((\log X)^{-4}+X^{-0.00003}))=o(1)$. [Carry and large-prime criteria](https://github.com/oakplank/mathematics/blob/ba6f9f027e2d3a7cb96df1c4ff6343e95668d9eb/erdos/400-factorial-excess/density-improvement.md)

Outside the discarded ordinary targets, an $o(1)$ fraction of the product box fails. Write $U\asymp X/A,\ V\asymp X/(SF)$ for the interval lengths. The box has $UVF SJ$ points. Every $n\in[X,2X]$ has $(1+o(1))UFJ/F$ representatives. The ratio of these two counts is $O(X)$, so at most $o(X)$ further targets can lose every representative. Summing over dyadic intervals proves the theorem. The summatory bound follows since $g_2(n)\ge0$.

The accompanying Python checker uses rational intervals for all logarithms, verifies the grid count by enumeration, and tests the modular split, conditional independence and both digit complements on every residue at $5^3$ and $5^4$. These finite checks concern the arithmetic and implementation. The full density theorem is a written proof.

## Acknowledgments

I used OpenAI Codex (GPT-6.2 Astra) to derive the arguments, draft the text, and write and run the verification code.
