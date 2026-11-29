# A single factorial word has at most three 2-adic zeros

Jacob Branch and OpenAI Codex, November 2026. Use the factorial words and notation in the [multiple-zero note](multiple-zeros.md). The argument uses the local Taylor expansion from [Durfee, Theorem 11.11](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/note.md). This auxiliary result has a written proof.

Every word has at most three zeros in $\mathbb Z_2$, counted with multiplicities. To see this, odd $x$ always give an odd value. On the even disc write $x=-4+2u$. By Durfee's Theorem 11.11, $F_e(-4+2u)=\sum c_i2^i u^i$ with $c_i\in\mathbb Z_2$. The constant term is $1-3e_1+6e_2-6e_3$, a nonzero integer of 2-adic valuation at most three. Thus the largest index at which the coefficients have maximum 2-adic absolute value is at most three. Strassmann's bound counts roots with multiplicity, by dividing out one linear factor at a time. In fact, for $e_1=0$ there are no zeros. For $e_1=1$ the root $-2$ is always present. The total multiplicity is at most one if $e_2=e_3$, at most two for $(e_2,e_3)=(1,0)$, and at most three for $(e_2,e_3)=(0,1)$.

The bound of three is attained even by three **distinct** zeros. Take indices $0,1,3,21$, and write $y=x+2$. The word is $y[y^2+(y-1)\prod_{j=1}^{19}(y+j)]$. At $y=0$ the bracket is $-19!\ne0$. For $y=2^8u$, divide the bracket by $2^{16}$. It becomes
$$
 H(u)=u^2-c(1-2^8u)\prod_{j=1}^{19}(1+2^8u/j),\qquad c=19!/2^{16}=1856156927625.
$$
Each $2^8/j$ belongs to $16\mathbb Z_2$. Since $c\equiv1\pmod8$, the integral polynomial $H$ is $u^2-1$ coefficientwise modulo 8. Hence $H(\pm1)\equiv0\bmod8$ and $H'(\pm1)$ each have valuation 1. Strong Hensel lifting gives one simple root in each class $\pm1\bmod4$. Together with $y=0$ these give three distinct simple zeros of the word. This auxiliary bound concerns a single word; the union $K_2$ over all words is uncountable.
