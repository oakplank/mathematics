# The typical minimum number of powers of two or three

Jacob Branch (@oakplank), with proof development and checks by OpenAI Codex. Research preprint, November 2026.

Let $h(n)$ be the fewest positive summands, each a power of two or a power of three, required to sum to $n$. Repetition is allowed. Define for $0<z<1$

$$P(z)=\frac{\log(1+z)}{\log2}+\frac{\log(1+z+z^2)}{\log3},\qquad c(z)=zP'(z).$$

There is a unique $z_*\in(0,1)$ such that $P(z_*)-c(z_*)\log z_*=1$. Its numerical value is approximately $0.1522809943$. Then

$$\frac{h(n)}{\log n}\ \longrightarrow\ c(z_*)=0.3444956653\ldots\quad\text{in natural density}.$$

This is a typical-input statement for positive summands. Hajdu and Tijdeman studied the least omitted integer for a prescribed number of summands, allowing several choices of coefficients including signs. [Hajdu and Tijdeman, §§1 and 4](https://math.unideb.hu/sites/default/files/inline-files/hajdtrev.pdf)

For every fixed $\epsilon>0$, the number of $2\le n\le X$ with $|h(n)/\log n-c(z_*)|>\epsilon$ is $O_\epsilon(X^{1-\delta_\epsilon})$ for some $\delta_\epsilon>0$.

## The digit representation used in the proof

Here is the consequence of Shmerkin's convolution theorem that we need. Choose rational digit frequencies in base two and in base three, with positive binary one frequency. If the sum of their entropies divided by the respective logarithms of the bases exceeds one, almost every $n$ can be written $e+f$ with digit costs at most the two prescribed means times $\log_2 n$ and $\log_3 n$, respectively, plus $o(\log n)$. More precisely, arbitrarily small fixed tolerances in these bounds suffice. [Shmerkin, Theorem 1.11 and §7](https://annals.math.princeton.edu/wp-content/uploads/annals-v189-n2-p01-s.pdf)

Fix a sufficiently large common block length $B$. In each base use words with the specified counts. In each binary block also require its last bit to be one. By Stirling's formula this extra condition changes the logarithmic alphabet size by $O(1)$, and the two resulting block dimensions still sum to more than one. At scale $M=2^J$ take all concatenations of whole words fitting in $[0,M/8)$, with leading zeros allowed where the words permit them. The place-value ranges in the two bases are comparable to $M$ within constants depending only on $B$. The convolution theorem at these comparable scales gives at least $2^{J-o(J)}$ distinct sums $s=e+f$ in $[0,M)$. Indeed each truncated expansion approximates its infinite fraction to one place unit and the convolution has full $L^2$ dimension uniformly in the relative scale. Thus covering numbers at mesh $1/M$ give the stated finite count.

For a uniform $u$ in $[0,M)$ let $D$ be the smallest number of binary bit flips taking $u$ to this sumset. This distance changes by at most one per bit and $\Pr(D=0)=2^{-o(J)}$. The bounded differences inequality gives $\mathbb E D=o(J)$, hence $D=o(J)$ in probability. Choose a nearest representable $s=e+f$. Then $M+u=(M+e+u-s)+f$. Correct the binary argument by subtracting the bits removed from $s$ and adding the bits set in $u$. A borrow crosses at most $O(B)$ positions without meeting an anchored one; if that one must also be subtracted, charge the next $O(B)$ positions to that new subtraction. The top one supplied by $M$ controls the last incomplete block and prevents a negative result. The extra binary cost is $O_B(D+1)$. The ternary argument keeps its original blocks. This gives the claimed costs for almost all integers in $[M,2M)$. Summing over dyadic intervals gives natural density one. [Uniform cell count and signed correction in detail](../../erdos/400-factorial-excess/density-entropy.md#the-digit-sets)

## The constant

To prove the lower bound, group the two kinds of summands and carry in each base. This gives $h(n)=\min_{e+f=n}(s_2(e)+s_3(f))$ for $e,f\ge0$. For $X\le n<2X$, both integers have at most $\log_pX+O(1)$ digits in their bases. Weight each pair of digit words by $z^{s_2(e)+s_3(f)}$, for fixed $0<z<1$. The sum of all these weights is $O_z(X^{P(z)})$ by the digit generating polynomials. The number of pairs of total cost $\le c\log X$ is at most $O_z(X^{P(z)-c\log z})$. Take $z=z_*$ and $c<c(z_*)$. The exponent is strictly less than one. Thus a vanishing fraction of integers in the interval admit this cost.

For the upper bound consider the binary digit distribution proportional to $(1,z)$ and ternary digit distribution proportional to $(1,z,z^2)$. The total normalized digit cost is $c(z)$. Their normalized entropies sum to $P(z)-c(z)\log z$. This sum increases strictly from zero to two, since its derivative is $-c'(z)\log z>0$. Here $zc'(z)$ is the sum of the two positive digit variances divided by the corresponding logarithms. This also proves existence and uniqueness of $z_*$. Take $z>z_*$ sufficiently close to $z_*$. Approximate its probabilities by positive rational frequencies with combined entropy still above one. Use these frequencies for the two block alphabets, retaining the last binary bit condition. Stirling's formula once again gives a dimension sum above one for fixed large $B$. The preceding Hamming correction proof now applies with these digit costs. Take $W=1$. The translated intervals for $d$ are $[2^J+2,2^{J+1}+2)$ and $R=2$, which costs at most two additional binary units. Thus on each interval outside $o(2^J)$ integers, $h(d)/\log d$ lies below any prescribed constant greater than $c(z_*)$, by first choosing $z$ and the rational approximation sufficiently close. Summing the dyadic estimates proves the density assertion.

For the power saving, leave a fixed positive cost margin after choosing the alphabets. The bound $O_B(D(u))$ then permits $D(u)\le\eta J$ for some fixed $\eta>0$. Since $\mathbb E D=o(J)$, bounded differences gives $\Pr(D>\eta J)\le\exp(-\eta^2J/2)$ for all sufficiently large $J$. The lower-tail count above already has a power saving. Summing over dyadic intervals proves the stated bound.

The digit-set construction and Hamming correction used above are proved in the [companion manuscript](../../erdos/400-factorial-excess/density-entropy.md#the-digit-sets). The [exact numerical checker](../../erdos/400-factorial-excess/check_density_entropy.py) also compares the cost formula with direct coin change for integers through 256.

[Download the paper (PDF)](pure-powers.pdf)
