# What survives when you bend a Cantor measure?

Start with a random number $X$. Choose its digits independently in base eight, giving $-1$, $0$ and $1$ equal chances. Its first digit contributes $-1/8$, $0$ or $1/8$. Its second contributes $-1/64$, $0$ or $1/64$, and so on. Now transform the number to $X+X^2$.

A Fourier coefficient tests for a repeating pattern at a chosen frequency. Think of each output value as placing an arrow on the unit circle. At frequency $\xi$, the arrow makes $\xi$ turns per unit of output. The Fourier coefficient is the average of those arrows. If they point in many directions and cancel, the average is small.

Banaji and Yu proved that curvature makes the average shrink at high frequencies under their hypotheses. They asked how fast it must shrink for a regular fractal measure. Our input has dimension $\log 3/\log 8$, about $0.5283$. Their proposed estimate would in particular bound each coefficient by a constant times $|\xi|^{-1/4}$. [Original question](https://arxiv.org/html/2503.07508v3#S5.Thmthm11)

The frequencies $64,4096,262144,\ldots$ expose a pattern. Two terms in the quadratic phase make exactly whole turns. Averaging over the independent digits then leaves enough alignment to give

$$
    \operatorname{Re}\widehat{\nu}(64^n)\ \ge\ \tfrac12(4/9)^n,
$$

where $\nu$ is the law of $X+X^2$. Relative to the proposed bound, the lower estimate grows by a factor of $8\sqrt2/9>1$ with every step. Eventually it exceeds any fixed constant. This answers Question 5.11 for the specified measure. The paper also explains the distinction between a measure and the set of points on which it lives. [Paper, exact example, and Lean proof](https://github.com/oakplank/banaji-yu-fourier-decay)
