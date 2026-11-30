# A lower bound for the three-factor limsup in Erdős #400

Jacob Branch (@oakplank), with proof development by Codex. Research preprint, 29 November 2026.

Let $g_3(n)$ be the greatest $a+b+c-n$ for positive integers with $a!b!c!\mid n!$. Then

$$
1.8963631\ldots=\rho:=\frac9{2+\log_2 3+\tfrac12\log_2 5}
\ \le\ \limsup_{n\to\infty}\frac{g_3(n)}{\log_2 n}\ \le\ 2.
$$

Li proved the upper bound. His density-one lower bound gives the coefficient $6\log 2/\log 12=1.67365\ldots$ in these units. Here we choose the target and use independent progressions for the three inputs. The conclusion concerns a subsequence. The gap between $\rho$ and $2$ remains open in this argument. [Li, Theorems 1.1 and 1.2](https://arxiv.org/html/2606.23661v2#S1.SS1) · [Erdős #400](https://www.erdosproblems.com/400)

## Allocating the prime powers

For $p=2,3,5$ put $E_p=2\rho\log_2 p/(p-1)-2$. We have $E_2+E_3+E_5=3$, with $1<E_3<1.01$ and $.20<E_5<.21$. Use the following exponents $e_{ip}$.

| Input | $p=2$ | $p=3$ | $p=5$ |
|---|---:|---:|---:|
| $a_1$ | $2-E_3$ | $E_3-1$ | $0$ |
| $a_2$ | $1-E_5$ | $0$ | $E_5$ |
| $a_3$ | $0$ | $1$ | $0$ |

Each row sums to one. Each column sums to $E_p$ and contains a zero. Take $e_{ip}=0$ at every other prime. Fix $0<\eta<1/10$. Define

$$
D_i=\prod_{p=2,3,5}p^{\lfloor(1-\eta)e_{ip}\log_p X\rfloor},
\qquad a_i=D_i u_i-1,
\qquad r=\lfloor(1-2\eta)\rho\log_2 X\rfloor .
$$

Choose $u_i$ independently and uniformly from $[X/D_i,2X/D_i)\cap\mathbb Z$, an interval of size $U_i\asymp X^\eta$. Put $m=a_1+a_2+a_3$ and $n=m-r$. Then $n\asymp X$. Write $W=(n+1)\cdots m$. The required divisibility holds if and only if the multinomial $m!/(a_1!a_2!a_3!)$ is divisible by $W$.

## Fixed primes

Let $s_p$ denote digit sum in base $p$. Legendre's formula gives the equivalent test $\sum_i s_p(a_i)-s_p(n)\ge r$ at each prime. Fix $p$ and put $j=v_p(D_i)$. We have

$$s_p(a_i)=(p-1)j+s_p((D_i/p^j)u_i-1).$$

The progression multiplier in the second term is a product of powers of fixed primes other than $p$ and is bounded by a fixed power of $U_i$. Li's digit normal-order theorem thus gives, in probability,

$$s_p(a_i)=\tfrac{p-1}{2}(1+(1-\eta)e_{ip})\log_p X+o(\log X).$$

For the target choose an index with $e_{ip}=0$ and condition on the other two parameters. The remaining multiplier is coprime to $p$. The uniform-in-shift form gives $s_p(n)=\tfrac{p-1}{2}\log_p X+o(\log X)$ in probability. Here the shift depends on the conditioned parameters, and the entire progression stays at size $\asymp X$. The proof of this shift extension from Li's character estimates is given in the two-factor note. [Shift estimate (3)](pointwise-constant.md) · [Li, §5](https://arxiv.org/html/2606.23661v2#S5)

At $p=2,3,5$ the resulting digit difference divided by $\log_2 X$ tends to

$$\frac{p-1}{2\log_2 p}\bigl(2+(1-\eta)E_p\bigr)
=(1-\eta)\rho+\eta\frac{p-1}{\log_2 p}>(1-2\eta)\rho.$$

At each $p\ge7$ the corresponding limit is $(p-1)/\log_2 p\ge6/\log_2 7>\rho$. Thus with probability $1-o(1)$ every prime up to any chosen fixed bound passes.

## Growing primes

Set $Y=(\log X)^4$. For $P<p\le Y$ set $t=\lfloor\eta\log_p X/4\rfloor$. The bottom $t$ digits of $a_1,a_2$ jointly have total variation distance $O(p^t/U_1+p^t/U_2)=O(X^{-\eta/2})$ from two independent uniform digit strings. Indeed every residue occurs with rounding error at most one in each progression. Take $P\ge7$. For independent strings each position has probability $(p-1)/(2p)\ge3/7$ of a digit sum at least $p$, independently of the other positions. Each such position produces a carry in $a_1+a_2$. A Chernoff bound gives at least $t/3$ carries except on an event of probability $O(e^{-ct}+X^{-\eta/2})$ with absolute $c>0$. Kummer's theorem counts those carries in $\binom{a_1+a_2}{a_1}$, which divides the multinomial.

Let $H=\max_{0\le j<r}v_p(m-j)$. Conditioning on $u_1,u_2$ gives

$$ \Pr(H>t/10)\le r\bigl(p^{-\lfloor t/10\rfloor-1}+1/U_3\bigr).$$

For each $p$, $v_p(W)\le r/(p-1)+H$ by counting multiples of successive prime powers. Choose $P$ sufficiently large in terms of $\eta$ that $r/(p-1)\le t/6$ throughout the range for all large $X$. This is possible because $\log p/(p-1)\to0$ and $t$ tends to infinity uniformly. The error sums above tend to zero since $t\gg_\eta \log X/\log\log X$ and $p^{-\lfloor t/10\rfloor-1}\le X^{-\eta/40}p^{1/10}$. Every remaining medium prime passes.

Finally take $p>Y$. For all large $X$ we have $p>r$. If $p\mid W$, then $p^h\mid m-j$ for a unique $0\le j<r$, where $h=v_p(W)$. If $a_i\bmod p>j$ for even one $i$, subtracting $a_i$ from $m$ requires a borrow at each of the first $h$ levels. Thus $p^h\mid\binom m{a_i}$, a divisor of the multinomial. Failure therefore requires both $a_1$ and $a_2$ to have residues below $r$. Given $a_1$ there are $O(r\log X)$ possible primes, since each divides some positive $a_1-j$, $0\le j<r$. For each candidate $p$ the independent $a_2$ occupies a residue below $r$ with probability at most $r(1/Y+1/U_2)$. The total failure probability is $O(r^2\log X(1/Y+1/U_2))=o(1)$.

A proportion $1-o(1)$ of parameter triples now meet every prime test. In particular such a target exists for every sufficiently large $X$. Since $\log_2 n=\log_2 X+O(1)$, letting $\eta$ decrease to zero gives the asserted lower bound.
