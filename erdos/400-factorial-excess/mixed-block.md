# Splitting an integer between binary and ternary digits

Jacob Branch (@oakplank), with proof development and checks by Codex. Research note, 29 November 2026.

Let $m=27$, $T=m^J$, $W=m^I$, $0\le I<J$. Choose $d$ uniformly among the integers $0\le d<T$. The construction below gives nonnegative integers $e_0,f_0,R$ with $e_0+f_0+R=d$ and $R<W$. Conditional on the processed leading digits, $R$ is uniform below $W$ and $e_0$ is fixed. As $J-I\to\infty$, with probability tending to one,

$$s_2(e_0)\le .1955\log(T/W),\qquad s_3(f_0)\le .4885\log(T/W).$$

Here $s_p$ is the base-$p$ digit sum and $\log$ is the natural logarithm. The constants include the cost of carries from one step to the next. The [application to Erdős #400](density-five.md) uses this split to correct a sum of two factorial arguments.

## One step

Process $k=J-1,\dots,I$ in that order. Put $V=m^k$, $Q=2^{\lfloor\log_2 V\rfloor}$ and $\theta=Q/V\in(1/2,1]$. The current integer has the form $zV+w$ with $0\le z<m$ and $0\le w<V$. From $z$ and $\theta$ alone choose $u$ by the finite rule below. It satisfies $0\le u\theta\le z$. Put $b=\lfloor z-u\theta\rfloor$ and $D=(z-b)V-uQ$, so $0\le D<V$. Add $uQ$ to $e_0$ and $(b+\lfloor(w+D)/V\rfloor)V$ to $f_0$. Keep $(w+D)\bmod V$ as the next residual. This preserves their sum. Conditional on $z$, addition of $D$ modulo $V$ preserves the uniform law. Induction gives independent uniform processed digits $z$ and the claimed conditional law of the final residual. Only $f_0$ uses the overflow decision. By subadditivity of digit sums, it suffices to bound the sum of the individual costs in each base.

Conditional on $z$, the binary cost is $s_2(u)$. The expected ternary cost is $F(z-u\theta)$, where $F$ is the linear interpolation of $s_3(i)$ between consecutive nonnegative integers. Indeed the probability of an overflow is exactly $D/V$.

## A finite choice rule

Partition $[1/2,1]$ into the 32 intervals $[j/64,(j+1)/64]$, $32\le j\le63$. Use the interval on the right at an internal boundary, and the last interval at 1. For each $z$ and $0\le u\le\lfloor64z/(j+1)\rfloor$, take $H$ to be the maximum of $F$ on $[z-u(j+1)/64,z-uj/64]$. Its endpoints and the integers inside suffice for this maximum. Minimize the tuple $(5s_2(u)+4H,s_2(u),H,u)$ in lexicographic order. Use the resulting $u$ throughout this interval. The choice gives the two separate cost bounds $s_2(u)$ and $H$.

The sequence $\theta=2^{-\{k\log_2 m\}}$ spends a proportion $\log((j+1)/j)/\log2$ of its steps in bin $j$. This follows from equidistribution of an irrational rotation; the geometric-series proof is uniform in its starting point, so $I$ can vary. Average the two cost bounds over the 27 possible leading digits and then over these bin frequencies. Divide by $\log27$ to express the bounds per natural logarithm of $T/W$. The [integer and rational checker](check_mixed_blocks.py) gives upper bounds below $.19541$ and $.48848$ respectively. It bounds $\log(1+x)$ above by $x-x^2/2+x^3/3$ for $x=1/j$ and uses $\log 2>.6931$, $\log 3>1.0986$. The latter two follow directly from the positive series $\log y=2\sum_{i\ge0}((y-1)/(y+1))^{2i+1}/(2i+1)$.

## Concentration including overflows

Model $d$ as the integer part of a uniform real in $[0,T)$. Every update in the original units adds or subtracts an integer. Taking integer parts thus gives the same leading digits and overflow decisions at every step. In normalized coordinates the transition takes $x=(z+y)/m$ to $x'=\{y+D/V\}$, with each conditional rotation preserving Lebesgue measure. Given $x'$, averaging an observable $h(x)$ of the previous state amounts to applying

$$P_k h(x')=m^{-1}\sum_{z=0}^{m-1} h\big((z+\{x'-D_z/V\})/m\big),$$

where $D_z$ is the choice for that digit at this step. If $h$ has bounded variation, then $\operatorname{Var}(P_k h)\le(2/m)\operatorname{Var}(h)$, where $\operatorname{Var}$ in this inequality denotes total variation. On each branch the rotation traverses the interval for digit $z$ with at most one wrap. Its variation is at most the variation on that interval plus the variation needed to join its endpoints. Summing the local variations costs at most the full variation. Endpoint values on null sets may be chosen by a one-sided limit.

Both costs at step $k$ are bounded functions of its incoming state. Each has bounded total variation by an absolute constant: there are 27 branches with at most one overflow step on each. Conditioning a cost $h$ on the state $l$ steps later applies $l$ of the operators above. Its oscillation about its mean is therefore $O((2/27)^l)$. Multiplying by the bounded later cost bounds their covariance by the same quantity. Consequently the variance of either total cost is $O(J-I)$. Chebyshev's inequality, the strict gaps above, and $\log(T/W)=(J-I)\log27$ prove both bounds simultaneously.
