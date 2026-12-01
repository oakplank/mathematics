#set document(title: "Exact collisions of binary and ternary digit sums", author: "Jacob Branch")
#set page(paper: "us-letter", margin: (x: .90in, top: .78in, bottom: .75in), numbering: "1", number-align: center)
#set text(font: "Libertinus Serif", size: 11pt)
#set par(justify: true, leading: .59em, spacing: .70em)
#show heading.where(level: 2): set text(size: 14.3pt)
#show heading.where(level: 3): set text(size: 12pt)
#show link: set text(fill: rgb("#264f65"))
#let sect = $∩$
#align(center)[
  #set par(justify: false)
  #text(size: 21pt, weight: "bold")[Exact collisions of binary and ternary digit sums]
  #v(5pt)
  Jacob Branch (\@oakplank)\
  #text(size: 9.6pt)[Research preprint · 1 December 2026]
]
#v(6pt)
*Abstract.* We give matching upper and lower bounds for the logarithmic growth exponent of the number of integers with equal binary and ternary digit sums. The exponent is $0.981512763473977611 dots$. The estimates hold in every fixed arithmetic progression, uniformly for shifts whose size is at most a fixed fraction less than one of the counting range.

== The collision exponent
<the-collision-exponent>
Let $s_b \( n \)$ be the sum of the digits of $n$ in base $b$. Put

$ P \( z \) = frac(log \( 1 + z \), log 2) + frac(log \( 1 + z^(- 1) + z^(- 2) \), log 3) - 1 \, #h(2em) kappa = min_(z > 0) P \( z \) = 0.98151276347 dots.h . $

For every fixed $0 lt.eq rho < 1$, positive integer $Q$, and residue $r med mod med Q$,

$ \# { 0 lt.eq n \, n + h < X : n equiv r med mod med Q \, med s_2 \( n \) = s_3 \( n + h \) } = X^(kappa + o \( 1 \)) #h(2em) upright("(1)") $

uniformly over integers $\| h \| lt.eq rho X$. In particular this gives both bounds for the same integer, $h = 0$. The assertion specifies the logarithmic exponent of the count. A multiplicative asymptotic formula remains open here.

De la Bretèche, Stoll and Tenenbaum gave this numerical exponent as an independence comparison for the unshifted asymptotic-ratio question and obtained the upper exponent $0.993702 dots.h$ for asymptotically equal digit sums. Spiegelhofer proved exact collisions, Drmota and Spiegelhofer obtained a joint local limit theorem in the main range, and Jelinek's two-base digit construction gives the lower exponent $0.970359 dots.h$ in this case. Deshouillers, Jelinek and Spiegelhofer obtained a power lower bound in prescribed binary--ternary index classes and exhibited every last significant base-12 factorial digit. The argument below chooses exact digit sums on long groups of positions. It uses a different relative scale at each group. A Fourier estimate allows most scales to carry both biased digit laws at once, uniformly in the two starting positions. #link("https://arxiv.org/pdf/1806.09670#page=2")[De la Bretèche--Stoll--Tenenbaum, Theorem 1.1] · #link("https://arxiv.org/abs/2105.11173")[Spiegelhofer] · #link("https://arxiv.org/abs/2501.00850")[Drmota--Spiegelhofer] · #link("https://arxiv.org/pdf/2608.14241")[Jelinek, §7] · #link("https://arxiv.org/abs/2412.09124")[Deshouillers--Jelinek--Spiegelhofer]

The weighted projection argument below proves the upper bound in (1). We prove the matching lower bound. All constants used to make the exponent exceed $kappa - epsilon.alt$ are fixed before $X$ tends to infinity.

== A Fourier estimate for one block
<a-fourier-estimate-for-one-block>
Let $b in { 2 \, 3 }$, $u > 0$, $w_j = u^j \/ Z_b \( u \)$, $Z_b \( u \) = sum_(j = 0)^(b - 1) u^j$. For $t gt.eq 1$ form the periodic density

$ F_(b \, t \, u) \( x \) = b^t product_(nu = 1)^t w_(d_nu \( x \)) thin psi \( { b^t x } \) \, $

where $d_nu$ is the $nu$-th digit after the point. Use either $psi = 1$ or a fixed continuous triangular function of integral 1 supported in $\[ 1 \/ 4 \, 3 \/ 4 \]$. Values at endpoints do not affect any integral. Both functions have bounded variation. In particular $integral_0^1 F = 1$. Write $D_w \( x \) = sum w_j e \( j x \)$, $e \( x \) = e^(2 pi i x)$. Reading one digit at a time gives

$ \| hat(F) \( a \) \| = lr(|integral_0^1 psi \( x \) e \( - a x \/ b^t \) thin d x|) product_(nu = 1)^t \| D_w \( a \/ b^nu \) \| . #h(2em) upright("(2)") $

The first factor is $O \( min \( 1 \, b^t \/ \| a \| \) \)$, with 1 as a bound also when $a = 0$.

For the minimizing $z_(*) = 1.216836525 dots.h$, there are open neighborhoods of the binary parameter $z_(*)$ and ternary parameter $1 \/ z_(*)$, and constants $c_2 \, c_3 > 0$ with $c_2 + c_3 < 1$, such that, uniformly in all block lengths,

$ sum_(R lt.eq \| a \| < 2 R) \| hat(F)_(b \, t \, u) \( a \) \| lt.double R^(c_b) #h(2em) \( R gt.eq 1 \) . #h(2em) upright("(3)") $

Here is a finite certificate for the strict inequality required. Put

$ M_b \( w \) = sup_(0 lt.eq x lt.eq 1) sum_(j = 0)^(b^2 - 1) \| D_w \( \( x + j \) \/ b \) \| thin \| D_w \( \( x + j \) \/ b^2 \) \| . $

Throughout $1.215 lt.eq z lt.eq 1.219$, the two-step bounds are $M_2 < 1.91$ at $u = z$ and $M_3 < 2.55$ at $u = 1 \/ z$. Thus one can take $c_2 = log \( 1.91 \) \/ \( 2 log 2 \)$ and $c_3 = log \( 2.55 \) \/ \( 2 log 3 \)$. They sum to less than $0.895$. The accompanying checker encloses trigonometric values and extends the finite grid estimates by derivative bounds. Alternatively, any certified strict pair with sum smaller than one suffices.

Indeed, summing the lowest two, then each next two, Fourier digits gives

$ sum_(0 lt.eq a < b^l) product_(nu = 1)^l \| D_w \( a \/ b^nu \) \| lt.double M_b \( w \)^(floor.l l \/ 2 floor.r) . $

This follows by summing the two highest free digits conditionally on all lower ones and iterating. A single unpaired digit costs at most $b$. For $2 R lt.eq b^t$ use $l = ceil.l log_b \( 2 R \) ceil.r$, discard the later factors which are at most 1, and extend the sum to a whole period. For $R gt.eq b^t \/ 2$ sum whole periods of the product in (2) and apply the first factor. This proves (3).

== Averages that are uniform in the starting positions
<averages-that-are-uniform-in-the-starting-positions>
Take $F \, G$ as in (2) at bases 2,3. Set

$ A_H \( a \, b \, lambda \) = 1 / H integral_0^H F \( x + a \) G \( lambda x + b \) thin d x . $

For every compact interval $J subset \( 0 \, oo \)$ and $H gt.eq 2$,

$ integral_J sup_(a \, b in bb(R)) \| A_H \( a \, b \, lambda \) - 1 \| thin d lambda lt.double_J frac(log \( 2 H \), H) \, #h(2em) upright("(4)") $

uniformly in both word lengths. For a product Fourier mode with frequencies $i \, j$, averaging bounds its magnitude by $min \( 1 \, 1 \/ \( H \| i + lambda j \| \) \)$ times the two absolute coefficients. The modes on either axis cost $O_J \( 1 \/ H \)$ by (3). For $\| i \|$ and $\| j \|$ comparable to $R$ up to constants depending on $J$, the integral of this kernel is $O_J \( log \( 2 H R \) \/ \( H R \) \)$. Summing dyadic scales gives (4), since $c_2 + c_3 < 1$. For widely different scales the denominator is at least a constant times the larger frequency. The same dyadic sum without the logarithm bounds these contributions. One can first use Fejér polynomials. Their absolute Fourier coefficients are bounded by the right side of (2). Dominated convergence of the integral of the bounded, piecewise continuous functions gives the estimate for $F \, G$. For fixed lengths the supremum on the left is continuous in $lambda$ on $J$: the averaged product is continuous jointly in $a \, b \, lambda$, by bounded convergence off finitely many digit boundaries, and the phases $a \, b$ range over a compact torus.

== Choosing the two digit sums in a block
<choosing-the-two-digit-sums-in-a-block>
Let $M_b \( u \) = sum j u^j \/ Z_b \( u \)$ denote the mean digit in this paragraph and write $H_b \( u \) = log Z_b \( u \) - M_b \( u \) log u$ for its entropy. The sign of

$ d \( z \) = M_2 \( z \) \/ log 2 - M_3 \( 1 \/ z \) \/ log 3 $

changes from negative to positive at $z_(*)$. It is strictly increasing, by positive digit variances. At $z_(*)$, $H_2 \( z_(*) \) \/ log 2 + H_3 \( 1 \/ z_(*) \) \/ log 3 - 1 = kappa$.

Fix $epsilon.alt > 0$. Choose $z_(-) < z_(*) < z_(+)$ very close to the root in the parameter neighborhoods of (3). Their entropy sums minus one exceed $kappa - epsilon.alt \/ 4$. For each of the two choices, fix a small tolerance $v > 0$ for deviations of either sum per unit of log scale. Choose it small compared with $min \( \| d \( z_(-) \) \| \, d \( z_(+) \) \)$ and $epsilon.alt$. Use (4) for each pair of base parameters $\( z \, 1 \/ z \)$ and for its four neighbors formed by multiplying one coordinate by $e^(plus.minus k)$, with $k > 0$ sufficiently small in terms of $v$. These finitely many parameters all stay in the open neighborhoods. A scale is good if all these averages, for every starting position, are between $1 \/ 2$ and $2$. Include both possible ternary word lengths when applying this test. By (4), the measure of the bad scales inside the compact interval is $O_J \( log \( 2 H \) \/ H \)$, up to a constant for the finite collection. The same holds for logarithmic measure there.

At a good scale, sample with density proportional to the product of the two main weights. Each of the two word digit sums is within $v L$ of its own tilted expectation, except with probability $O \( e^(- c_v L) \)$, when the two word lengths are $L \/ log b + O \( 1 \)$. To verify this, perturb the relevant real parameter by $e^k$ or $e^(- k)$. The ratio of the normalized integrals is at most 4. The other factor in the exponential moment is exactly $\( Z_b \( u e^(plus.minus k) \) \/ Z_b \( u \) \)^t$. Taylor's formula gives a linear term $plus.minus k t M_b \( u \)$ and remainder $O \( t k^2 \)$. Exponential Markov with small fixed $k$ gives the asserted bound. At least a fixed positive fraction of the weighted integral therefore lies on the selected words. On them the main product of densities is at most a constant times

$ exp #h(-1em) (L \[ 2 - H_2 \( z \) \/ log 2 - H_3 \( 1 \/ z \) \/ log 3 + O \( v \) \] + O \( 1 \)) . $

This follows by writing the products of the digit weights in terms of the two actual sums. The bounded terminal triangular function only changes the constant. Thus the unweighted measure fraction selecting these words is at least $exp \( - L \[ 2 - H_2 \( z \) \/ log 2 - H_3 \( 1 \/ z \) \/ log 3 + O \( v \) \] - O \( 1 \) \)$.

== From blocks to the same integer
<from-blocks-to-the-same-integer>
Take $Y = 2^J \, med Z = 3^K$ the least powers at least $X$, $lambda_0 = Y \/ Z$, and $xi = h \/ Z$. Use a real parameter $x$ on the interval where $0 lt.eq Y x \, Y x + h < X$. Its length is at least $\( 1 - rho \) \/ 2$. The two real expansions are those of $x$ in binary and $lambda_0 x + xi$ in ternary. Their first $J \, K$ digits encode exactly $floor.l Y x floor.r$ and $floor.l Y x floor.r + h$, respectively. At binary depth $j$, track the first

$ l \( j \) = floor.l log_3 \( 2^j \/ lambda_0 \) floor.r - 3 $

ternary digits. A dyadic parent is admissible if this ternary prefix is constant throughout its interior. There is an initial admissible parent at a fixed sufficiently large $j_0 = j_0 \( rho \)$, contained in the permitted interval. Indeed the ternary boundary spacing in the $x$ coordinate is between 27 and 81 dyadic cell widths.

Take an integer $g$ large, $H = 2^g$, and then an integer $B$ much larger than $g$, both fixed independently of $X \, h$. At a step from $j$ to $j + B$ leave the first $g$ binary levels and the first $l \( j + g \) - l \( j \)$ ternary levels free. The tested binary word ends at $j + B$, the ternary word at $l \( j + B \)$. Their lengths are $L \/ log 2 \, L \/ log 3 + O \( 1 \)$, with $L = \( B - g \) log 2$. On a parent, the coordinate $2^(j + g) x$ spans an interval of length $H$\; the scale multiplying it in the ternary test is

$ lambda_j = lambda_0 thin 3^(thin l \( j + g \)) \/ 2^(j + g) in \[ 1 \/ 81 \, 1 \/ 27 \] . $

All starting translations are allowed in (4). Use the triangular terminal function in the ternary factor. Every successfully measured point is at least one quarter of the final ternary cell width from its boundary. Hence its entire final #emph[dyadic] cell is inside the same ternary cell. Also the selected binary word is constant on this dyadic cell. The count of admissible children with the stated digit sums is at least $2^B$ times the selected measure fraction. For either sign, by the entropy and tolerance choices this is at least $2^(B \( kappa - epsilon.alt \))$ once $B$ is large. At a bad scale one can keep at least $2^B - 2 - 2^B \/ 27$ admissible children without any word restriction.

The phases ${ log_3 \( 2^(j + g) \/ lambda_0 \) }$ for $j = j_0 + i B$ form an irrational rotation with increment $B log_3 2$. Their bad proportion in #emph[every] sufficiently long string of consecutive steps is arbitrarily small by first fixing $g$ large. More precisely, choose a continuous majorant of the bad indicator with small integral from (4): the sum of twice the sup errors, capped at 1, serves where an average is outside $\[ 1 \/ 2 \, 2 \]$. Take both possible word lengths to remove the switching boundary. A small continuous cap near the endpoints of the phase interval removes its jump on the circle. The uniform ergodic theorem for a circle rotation then gives the same upper estimate up to any fixed positive amount for all strings longer than some $M_0 \( B \, g \)$, independently of $lambda_0$. This order of choices works because (4) is uniform in the word lengths.

In each admissible parent the difference $D$ of the two prefix sums is fixed. When $D gt.eq 0$ choose the $z_(-)$ test at the next good step, and when $D < 0$ choose $z_(+)$. For all sufficiently large $B$ the contribution of the free initial digits is $O \( g + 1 \)$, so good steps change the difference in the chosen direction by at least $c B$, for some $c > 0$ depending on the two tilts. The absolute change on any step is at most $C B$ for an absolute constant $C$. Choose the allowed bad fraction less than $c \/ \( 2 \( C + c \) \)$ before choosing $g \, B$. Then along any stretch of at least $M_0$ steps where the sign remains constant, the net change is toward zero. Breaking at the most recent sign change proves $\| D \| lt.eq C_(B \, g \, rho)$ at every chosen parent, uniformly in $X \, h$. This bound also covers the first $M_0$ steps and the bounded initial prefixes. Both good and bad steps have at least $2^(B \( kappa - epsilon.alt \))$ children. The bad step incurs no additional loss for large $B$.

== The last interval
<the-last-interval>
We use the terminal lemma proved in the final section. For any fixed $C_1 \, C_2 \, Q$, all sufficiently large $W$, any integer $0 lt.eq c lt.eq C_1 W$, $\| j \| lt.eq C_2$ and any residue $r' med mod med Q$, there is an integer $0 lt.eq x < W$, $x equiv r' med mod med Q$, with

$ s_2 \( x \) - s_3 \( x + c \) = j . #h(2em) upright("(5)") $

The final section proves (5) uniformly in the stated offset.

Stop at a depth $j = j_0 + i B$ for which $W = Y \/ 2^j$ lies between a fixed sufficiently large $W_0$ and $2^B W_0$. Each parent is an interval of $W$ consecutive possible integers, starting at $m W$, and $W$ is a power of 2. The ternary prefix of $m W + h + x$ is constant on $0 lt.eq x < W$, leaving a low part $c + x$ with $0 lt.eq c < 81 W$ by the definition of $l \( j \)$. The binary low part is $x$. Apply (5) to cancel the bounded prefix difference and enforce $n = m W + x equiv r med mod med Q$. Each parent gives a distinct exact solution. The number of parents is at least $\( X \/ O_(B \, g \, rho \, Q) \( 1 \) \)^(kappa - epsilon.alt)$. Since $epsilon.alt$ was arbitrary this proves (1).

== The upper bound by weighted projection
<the-upper-bound-by-weighted-projection>
Fix multiplicatively independent integer bases $p \, q gt.eq 2$. Let $w_0 \, dots.h \, w_(p - 1)$ and $v_0 \, dots.h \, v_(q - 1)$ be positive digit probabilities summing separately to one. Write

$ d_p = - log \( max w_i \) \/ log p \, #h(2em) d_q = - log \( max v_j \) \/ log q . $

Let $mu_p \, mu_q$ be the laws of $sum_(j gt.eq 1) D_j p^(- j) \, sum_(j gt.eq 1) E_j q^(- j)$ for independent digits in each base, with these probabilities. For $lambda$ in any fixed compact subinterval of $\( 0 \, oo \)$, any interval $I$ of length $r$ and $sigma < min \( 1 \, d_p + d_q \)$,

$ \( mu_p * S_(- lambda) mu_q \) \( I \) med lt.double_sigma r^sigma . #h(2em) upright("(U1)") $

Here $S_c$ scales by $c$, and $*$ is the distribution of the sum of independent variables. Reflection can be applied to all digits in the second measure.

To justify uniformity, the separated homogeneous systems have digit $L^t$ dimensions $- log sum w_i^t \/ \( \( t - 1 \) log p \)$ and $- log sum v_j^t \/ \( \( t - 1 \) log q \)$. Exact finite-word translations are separated by $p^(- j)$ and $q^(- j)$. For any fixed $1 < t < oo$, Shmerkin's Theorem 1.11, applied in the irrational rotation model of Lemma 7.1 as in the proof of Theorem 7.2, gives the mesh $L^t$ exponent equal to the minimum of 1 and the sum of these two dimensions, uniformly in the rotation phase. Equivalently, the sum of $t$-th powers of the cell masses on mesh $r$ is at most $r^(\( t - 1 \) \( min \( 1 \, D_p \( t \) + D_q \( t \) \) - o \( 1 \) \))$. On the fundamental compact scale interval the estimate holds for every relative dilation. Cover a fixed larger compact interval by multiplying or dividing by a bounded number of base-$q$ contractions. The self-similar decomposition into finitely many translated copies gives the same upper bound for larger dilations. Conversely any one copy of positive mass gives the bound for smaller dilations. An interval meets at most a constant number of comparable mesh cells. The largest cell mass is at most the $t$-th root of the sum of the $t$-th powers. Taking $t$ sufficiently large gives (U1), since $D_p \( t \) arrow.r d_p$ and $D_q \( t \) arrow.r d_q$. These are upper bounds, uniform in the center of the interval. #link("https://annals.math.princeton.edu/wp-content/uploads/annals-v189-n2-p01-s.pdf")[Shmerkin, Lemma 1.7, Theorem 1.11, Lemma 7.1 and Theorem 7.2]

Take $k = ceil.l log_p X ceil.r \, med l = ceil.l log_q X ceil.r$. For $x < p^k$, let $W \( x \)$ be the product of its $k$ digit probabilities, including leading zeros; use $V \( y \)$ at length $l$ in the other base. The product of the two digit cylinders has mass $W \( x \) V \( y \)$. Put $lambda = q^l \/ p^k$. If $y = x + h$, the first coordinate minus $lambda$ times the second lies in $\[ \( - h - 1 \) \/ p^k \, \( - h + 1 \) \/ p^k \]$. Each $x$ gives a disjoint product cylinder up to endpoints of zero measure. Equation (U1) therefore gives

$ sum_(0 lt.eq x \, x + h < X) W \( x \) V \( x + h \) lt.eq X^(- min \( 1 \, d_p + d_q \) + o \( 1 \)) \, #h(2em) upright("(U2)") $

uniformly in $h$. Overlaps of the projected intervals are allowed. All product cylinders are counted by the probability of one event in the original product space.

For binary digits take $w_i = z^i \/ \( 1 + z \)$. For ternary digits take $v_j = z^(- j) \/ \( 1 + z^(- 1) + z^(- 2) \)$. For $\| s_2 \( x \) - s_3 \( x + h \) \| lt.eq eta \( X \) log X$ with $eta \( X \) arrow.r 0$, each pair has

$ W \( x \) V \( x + h \) gt.eq \( 1 + z \)^(- k) \( 1 + z^(- 1) + z^(- 2) \)^(- l) X^(- \| log z \| eta \( X \)) . $

The minimizing $z = z_(*)$ is the unique positive solution of

$ frac(z, \( 1 + z \) log 2) = frac(z + 2, \( z^2 + z + 1 \) log 3) . $

The left side increases and the right side decreases. At this root $1.2168 < z_(*) < 1.2169$ and $d_2 + d_3 > 1.69$. Thus (U2) uses its full exponent 1. Counting cylinders gives the asserted bound. For the asymptotic-ratio statement, $s_2 \( n \) = O \( log n \)$, and splitting off $n lt.eq X^epsilon.alt$ for any small fixed $epsilon.alt > 0$ makes the width $o \( log X \)$ uniform on the remaining sequence.

== Proof of the terminal lemma
<proof-of-the-terminal-lemma>
#strong[Lemma.] Fix $C_1 \, C_2 gt.eq 0$ and an integer $Q gt.eq 1$. There is $W_0 = W_0 \( C_1 \, C_2 \, Q \)$ with the following property. For every $W gt.eq W_0$, integer $0 lt.eq c lt.eq C_1 W$, integer $\| t \| lt.eq C_2$, and class $r med mod med Q$, some integer $0 lt.eq x < W$ satisfies

$ x equiv r med \( mod med Q \) \, #h(2em) s_2 \( x \) - s_3 \( x + c \) = t . $

We prove the lemma uniformly in the integer shift and the residue class.

=== Prescribe exact changes
<prescribe-exact-changes>
Write $Q = 2^e 3^f Q_0$ with $\( Q_0 \, 6 \) = 1$. Put $T = log W$. Take an odd integer $m asymp sqrt(T) \/ \( log T \)^2$ and $J = ceil.l \( log T \)^4 ceil.r$. We will arrange digit changes $j m$ for each $- J lt.eq j lt.eq J$. For the common low variable $v$, reserve $v equiv r med mod med 2^e$ and $v equiv r + c med mod med 3^f$.

For each sign and each $2^k lt.eq J$, reserve one block in each base. Let the blocks start at binary position $a gt.eq e$ and ternary position $b gt.eq f$, above earlier blocks and their guard digits. Use the shift $d = Q_0 2^a 3^b$, a multiple of $Q$. Write $u_2 = Q_0 3^b$ and $u_3 = Q_0 2^a$. In the binary block of length $A$ prescribe the value $2^A - u_2$, followed by a zero guard. In the ternary block of length $B$ prescribe the value $3^B - u_3$ and a zero guard. Require $2^A > u_2$, $3^B > u_3$. Addition of $d$ replaces each block with zeros and its guard with 1. The changes of digit sum are $s_2 \( u_2 \) - A$ and $s_3 \( u_3 \) - 2 B$. This follows by complementing the digits of $u_i - 1$ and using that $u_i$ is a unit in its base.

For the desired difference $w = plus.minus m 2^k$, choose integers $A \, B$ solving

$ s_2 \( u_2 \) - s_3 \( u_3 \) - A + 2 B = w . $

Choose $B$ large enough that $A = s_2 \( u_2 \) - s_3 \( u_3 \) + 2 B - w$ meets its lower bound. This takes $A + B = O_Q \( 1 + a + b + \| w \| \)$. Thus, after $O \( log J \)$ blocks, the largest reserved positions are at most $C_Q^(O \( log J \)) \( 1 + m J \) = T^(1 \/ 2 + o \( 1 \))$. Fill any gaps with zeros. The Chinese remainder theorem fixes one residue modulo $E = 2^alpha 3^beta$ with least residues $R_2 \, R_3$ at its two prime powers. The prescribed changes use disjoint positions and their own guards. Adding the shifts for the binary expansion of $\| j \|$, with the appropriate sign, produces a nonnegative multiple $d_j$ of $Q$ with digit-difference change $j m$. Also $d_0 = 0$. Uniformly in the original residues,

$ log E = O \( T^(1 \/ 2 + o \( 1 \)) \) \, #h(2em) max_j d_j = W^(o \( 1 \)) . $

=== Match the means with a moving shift
<match-the-means-with-a-moving-shift>
Let $a_2 = 1 \/ \( 2 log 2 \)$, $a_3 = 1 \/ log 3$, and $gamma = a_2 \/ a_3 = log 3 \/ log 4$. Set $tau = 1 \/ 20$, take $P = 2^A asymp W^tau$ and let $V = floor.l P \/ 4 floor.r$. Define

$ b_0 = s_2 \( R_2 \) - a_2 log \( 2^alpha \) - s_3 \( R_3 \) + a_3 log \( 3^beta \) . $

Uniformly, $b_0 = o \( T \)$. Choose a power $S = 3^b$ by rounding

$ log S = \( 1 - gamma + tau \) T - b_0 \/ a_3 + O \( 1 \) . $

Set $I = floor.l W \/ \( 4 P S \) floor.r = W^(gamma - 2 tau + o \( 1 \))$. Both $P$ and $S$ are $o \( I \)$, since $3 tau < gamma$ and $3 tau < 2 gamma - 1$. Also $P = o \( S \)$.

Take the least $0 lt.eq z < P S$ with $z equiv 0 med mod med P \, med z equiv - c med mod med S$. Write

$ x = P S i + z + v \, #h(2em) I lt.eq i < 2 I \, quad V lt.eq v < 2 V . $

Choose $v equiv R_2 med mod med 2^alpha \, med v equiv R_3 med mod med 3^beta$, and $v equiv r - P S i - z med mod med Q_0$. For large $W$, $2^alpha divides P \, med 3^beta divides S$. Then $x equiv r med mod med Q$. The identities

$ s_2 \( x \) = s_2 \( S i + z \/ P \) + s_2 \( v \) \, #h(2em) s_3 \( x + c \) = s_3 \( P i + \( z + c \) \/ S \) + s_3 \( v \) $

are exact because $v < P \, S$. The two high arguments have sizes $asymp S I$ and $asymp P I$ uniformly in $c$. Indeed $z \/ P < S$ and $\( z + c \) \/ S < P + C_1 W \/ S = O_(C_1) \( P I \)$. Their lower bounds follow from $i gt.eq I$. The new low residue at 3 incorporates $c$ before $b_0$ and $S$ are chosen. Thus no unknown digit bias survives in the centering equation.

For each $i$, write $v = d k + c_i$ with $d = E Q_0$ and $c_i$ the least permissible residue. The interval for $k$ has $K asymp V \/ d = W^(tau - o \( 1 \))$ indices. The variable binary and ternary low arguments after stripping the fixed digits have strides $A_2 = d \/ 2^alpha \, med A_3 = d \/ 3^beta$, both at most $K^(1 \/ 100)$ for all sufficiently large $W$. Their offsets are $floor.l c_i \/ 2^alpha floor.r \, med floor.l c_i \/ 3^beta floor.r$. The two strides are units in their own bases. Each stripped argument has size comparable to its stride times $K$.

=== Elementary concentration
<elementary-concentration>
Consider $N$ consecutive values $u_n = A n + B$ of size between positive constant multiples of $A N$, with $A lt.eq N$ and $\( A \, b \) = 1$, $b in { 2 \, 3 }$. Suppose $log N asymp T$. Pad them to a common length $L = log_b \( A N \) + O \( 1 \)$ and split the digits at $b^k lt.eq N < b^(k + 1)$. Each low $k$-digit word has probability at most $1 \/ b^k + 1 \/ N lt.double b^(- k)$. Each high $L - k$ digit word specifies an interval of length $b^k$, so its probability is at most $\( b^k \/ A + 1 \) \/ N lt.double b^(- \( L - k \))$. Here $A lt.eq N < b^(k + 1)$ bounds the second summand. Each piece separately has probability at most a constant times that of the uniform digit word. Hoeffding's inequality on each of the two uniform words and a union bound give

$ s_b \( u_n \) = a_b log \( A N \) + O \( sqrt(T) log T \) $

outside a proportion $O \( exp \[ - c' \( log T \)^2 \] \)$. The constants depend on the size-comparison constants, which are fixed here. This proof needs no Diophantine estimate for the stride.

Apply this first to the two high arguments with $N = I$. Keep a proportion $1 - o \( 1 \)$ of the indices $i$. For each retained $i$, apply it to the two stripped low arguments with $N = K$. The combined center of $F \( x \) = s_2 \( x \) - s_3 \( x + c \)$ is

$ a_2 log \( S I V \) - a_3 log \( P I V \) + b_0 = O \( 1 \) . $

In fact $S I V asymp W$, $P I V asymp W P \/ S$, and the formula defining $S$ cancels the terms of order $T$ and $b_0$. For each retained $i$, all but $O \( K exp \[ - c' \( log T \)^2 \] \)$ indices have $\| F \( x \) \| = O \( sqrt(T) log T \)$.

=== Force the target residue
<force-the-target-residue>
Here is a derivation of the Fourier step for the varying low digits. It gives uniformity in $c_i$ and in the fixed high contribution at each $i$.

Let $theta = u \/ m$, $1 lt.eq u < m$. Choose $P_2 = 2^ell asymp K^(1 \/ 5)$, $P_3 = 3^s asymp K^(1 \/ 5)$ and $H = floor.l K^(1 \/ 20) floor.r$. With $e \( y \) = exp \( 2 pi i y \)$, define $f \( v \) = e \( theta s_2 \( v \) \)$ on $0 lt.eq v < P_2$. Use the normalized finite Fourier transform. The weights $nu \( j \) = \| hat(f) \( j \) \|^2$ sum to 1 and factor as

$ nu \( j \) = product_(k = 1)^ell cos^2 #h(-1em) #scale(x: 120%, y: 120%)[\(] pi \( theta - j \/ 2^k \) #scale(x: 120%, y: 120%)[\)] . $

Given the lower $k - 1$ digits of $j$, the factors on its two possible branches at level $k$ sum to 1. Two successive arguments $t \, t'$ obey $2 t' - t = theta med mod med 1$. Hence $parallel t parallel^2 + parallel t' parallel^2 gt.eq parallel theta parallel^2 \/ 5$, where $parallel dot.op parallel$ is distance to the nearest integer. Since $cos^2 \( pi t \) lt.eq exp \( - 4 parallel t parallel^2 \)$, any specified final $b$ digits have conditional mass at most $C exp \( - c b parallel theta parallel^2 \)$. Conditional statements are needed only at positive-mass prefixes.

Choose $2^b lt.eq H < 2^(b + 1)$. After conditioning on the first $ell - b$ low digits of $j$, the possible $A_2 j \/ P_2$ form a grid with spacing $2^(- b) med mod med 1$, as $A_2$ is odd. Each arc of length $1 \/ H$ contains at most two possibilities. Thus every such arc has mass $O \( exp \[ - c \( log H \) parallel theta parallel^2 \] \)$ under the pushforward of $nu$.

Write $C \( h \) = P_2^(- 1) sum_(v med mod med P_2) f \( v + h \) overline(f \( v \))$ with cyclic arguments. Then $C \( h \) = sum_j nu \( j \) e \( j h \/ P_2 \)$. Majorize the average of $\| C \( A_2 h \) \|^2$ for $1 lt.eq h lt.eq H$ by four times its normalized triangular average for $\| h \| < 2 H$. The resulting Fourier kernel is bounded by $C_0 \( 1 + H parallel y parallel \)^(- 2)$. Partition the circle into arcs of length $1 \/ H$ about each second frequency. The arc bound, followed by the convergent sum of $\( 1 + k \)^(- 2)$, gives

$ H^(- 1) sum_(1 lt.eq h lt.eq H) \| C \( A_2 h \) \|^2 lt.double exp \[ - c \( log H \) parallel theta parallel^2 \] . $

Apply van der Corput's differencing inequality to the mean of the two-base phase $e \( theta F \( x \) \)$ over the $K$ low indices. For a shift $h lt.eq H$ the low cyclic digit-difference formula is exact in each base apart from carries out of $P_b$. For base $b$ the proportion of carry exceptions is $O \( A_b H \/ P_b + P_b \/ K \)$. This follows by counting the last $A_b h$ residues of a full cycle, with one incomplete cycle. Boundary indices cost $O \( H \/ K \)$. The cyclic pair of residues has period $P_2 P_3$. Chinese remaindering factors its complete-period correlation into the two single-base correlations. The incomplete-period error is $O \( P_2 P_3 \/ K \)$, and the ternary correlation has modulus at most 1. Cauchy--Schwarz, the displayed estimate and van der Corput give, with some absolute $delta > 0$,

$ #scale(x: 120%, y: 120%)[\|] bb(E)_k e \( theta F \( x \) \) #scale(x: 120%, y: 120%)[\|] lt.double K^(- delta) + exp \[ - delta \( log K \) \/ m^2 \] . $

All omitted powers of $K$ decay because $A_b lt.eq K^(1 \/ 100)$. Also $parallel theta parallel gt.eq 1 \/ m$. A fixed phase from the high digits changes only the argument of the mean.

Now $log K \/ m^2 gt.double \( log T \)^4$, so Fourier inversion on $bb(Z) \/ m bb(Z)$ gives at least $K \/ \( 2 m \)$ indices with $F \( x \) equiv t med mod med m$ for large $W$. The concentration exceptions have size $o \( K \/ m \)$. Choose a surviving index. It satisfies $F \( x \) - t = j m$ with $\| j \| lt.eq J$, since $J m asymp sqrt(T) \( log T \)^2$ and $t$ is bounded. Adding $d_(- j)$ gives $F \( x + d_(- j) \) = t$ by the reserved blocks. The change preserves the requested residue. The variable $x$ is initially below $3 W \/ 4$ for large $W$, as $z < P S = o \( W \)$. The shifts are $W^(o \( 1 \))$. Also $v + d_(- j) < P \, S$ for large $W$. Every bound used to choose the threshold depends only on $Q \, C_1 \, C_2$ and fixed absolute constants. This proves the lemma.

#strong[Contributions and review.] Jacob Branch directed the research. OpenAI Codex developed the proofs and numerical certificate. A separate Codex session checked both bounds and derived the terminal argument printed here. Independent human review is pending.
