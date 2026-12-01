#set document(title: "Compulsory denominators in shortest Egyptian fraction expansions", author: "Jacob Branch")
#set page(paper: "us-letter", margin: (x: .90in, top: .78in, bottom: .75in), numbering: "1", number-align: center)
#set text(font: "Libertinus Serif", size: 11pt)
#set par(justify: true, leading: .59em, spacing: .70em)
#show heading.where(level: 2): set text(size: 14.3pt)
#show heading.where(level: 3): set text(size: 12pt)
#show link: set text(fill: rgb("#264f65"))
#let sect = $∩$
#align(center)[
  #set par(justify: false)
  #text(size: 21pt, weight: "bold")[Compulsory denominators in shortest Egyptian fraction expansions]
  #v(5pt)
  Jacob Branch (\@oakplank)\
  #text(size: 9.6pt)[Research preprint · 1 December 2026]
]
#v(6pt)
*Abstract.* Let $k(N)$ be the fewest distinct unit fractions with denominators at least $N$ that sum to one. For almost every $N$ at which the minimum rises by one, every shortest expansion at the new cutoff contains the exact denominator $2N$. We also locate arbitrarily many common denominators in prescribed intervals at typical one-step and two-step increases.

== The compulsory denominator
<the-compulsory-denominator>
An Egyptian fraction expansion of one is a list of distinct positive integers whose reciprocals sum to one. For a cutoff $N$, let $k \( N \)$ be the least length of an expansion using denominators at least $N$. Write $C_N$ for the intersection of the denominator sets of all shortest expansions at this cutoff and $Delta \( N \) = k \( N + 1 \) - k \( N \)$.

#strong[Theorem 1.] For all but $o \( X \)$ integers $N lt.eq X$ with $Delta \( N \) = 1$, the integer $2 N$ belongs to $C_(N + 1)$.

The step-frequency theorem gives the set ${ Delta \( N \) = 1 }$ natural density $3 - e$, about 28.17%. Thus a set of that density satisfies both the step condition and the compulsory-denominator conclusion. No frequency for other cutoffs is implied. #link("https://github.com/oakplank/mathematics/blob/cae7d90a6cef6cac4d2cfeaffd84b0f25b869a59/erdos/295/successive-cutoffs/paper.md")[Step-frequency theorem and its proof]

#strong[Proof.] We recall two estimates from the step-frequency paper. In every fixed closed band strictly inside the interval from the cutoff to $e$ times the cutoff, every shortest list misses at most $O \( log log N \)$ positions. In a fixed band above $e$ times the cutoff by a positive linear margin, it uses at most $O \( log log N \)$ positions. Its four-term construction at $m = N$ gives, outside a density-zero set of $N$, more than any fixed multiple of $log log N$ rows of four distinct denominators near $8 N \/ 3$. Each row has total reciprocal mass $3 \/ \( 2 N \)$, and a forbidden position blocks at most four rows for the selected seed. The rows lie between $2.6 N$ and $2.70 N$. #link("https://github.com/oakplank/mathematics/blob/cae7d90a6cef6cac4d2cfeaffd84b0f25b869a59/erdos/295/successive-cutoffs/paper.md")[Band estimates and four-term construction]

Fix an optimum at $N + 1$. The four-term band is strictly inside $\( N + 1 \, e \( N + 1 \) \)$ for sufficiently large $N$. At least one row is wholly occupied. Suppose the optimum lacked $2 N$. Remove the four entries of an occupied row and insert $N$ and $2 N$. The total mass stays at one because

$ 1 / N + frac(1, 2 N) = frac(3, 2 N) . $

The two new denominators are distinct and vacant, and all entries now satisfy the cutoff $N$. This produces a representation with $k \( N + 1 \) - 2$ terms. If $Delta \( N \) = 1$, that is one fewer than the minimum $k \( N \)$. The contradiction holds for every optimum on the same set of cutoffs.

#strong[A small example.] At $N = 5$ the minima are $k \( 5 \) = 10$ and $k \( 6 \) = 11$. The four shortest lists at cutoff 6 all contain 10. For example, one shortest list is $\( 6 \, 7 \, 8 \, 9 \, 10 \, 12 \, 14 \, 15 \, 18 \, 24 \, 28 \)$. The accompanying exact search enumerates all four over unrestricted denominators.

== Further compulsory denominators
<further-compulsory-denominators>
#strong[Theorem 2.] Let $K$ be a fixed positive integer and $N J = { N x : x in J }$. For each fixed nonempty open interval $J subset \( e \/ 2 \, e \/ \( e - 1 \) \)$,

$ \# { N lt.eq X : Delta \( N \) = 2 \, med \| C_N sect N J \| < K } = o \( X \) . $

For each fixed nonempty open interval $J' subset \( e \/ 2 \, e \/ \( 4 - e \) \)$,

$ \# { N lt.eq X : Delta \( N \) = 1 \, med \| C_(N + 1) sect N J' \| < K } = o \( X \) . $

Here almost every refers to natural density. Neither the interval nor $K$ varies with $X$. The earlier frequency theorem gives density $e - 2$ for the two-term increases.

Fix a rational $rho in \( e \/ 2 \, e \/ \( e - 1 \) \)$. Let $a = 1 - 1 \/ rho$. Then $0 < a < 1 \/ e$. Fix a rational $w$ with

$ 2 \/ e < w < min \( 1 \, 3 \/ e - a \) . $

Such a number exists since $a < 1 \/ e$. We use the earlier fixed-weight split lemma with only two choices of weight and arity. For almost every $N$, it provides at least $\( log N \)^gamma$ pairwise disjoint pairs of mass $w \/ N$ near $\( 2 \/ w \) N$, and as many disjoint triples of mass $\( w + a \) \/ N$ near $\( 3 \/ \( w + a \) \) N$, for any fixed $0 < gamma < log 3 - 1$. Choose the fixed relative widths small enough that the pairs are in a closed band strictly between $2 N$ and $e N$ and the triples are in a closed linear band strictly above $e N$. The bands do not contain $N$ or $rho N$. The lemma fixes the rational weight before taking its density limit. The arithmetic lemma is proved in the last section.

Take any optimum $A$ at one of these $N$ with $Delta \( N \) = 2$ and $d = rho N$ integral. Necessarily $N in A$, since otherwise $A$ is feasible at $N + 1$. Suppose $d$ is missing. The band bounds leave $O \( log log N \)$ holes in the pair band and $O \( log log N \)$ occupied terms in the triple band. Choose an entirely occupied pair and an entirely vacant triple. The identity

$ 1 / N + w / N = 1 / d + frac(w + a, N) $

replaces $N$ and the pair by $d$ and the triple. Every resulting denominator is at least $N + 1$. The list has $k \( N \) + 1$ distinct terms. This contradicts $Delta \( N \) = 2$. The good set for the two split families is independent of the choice of optimum. Hence $d in C_N$.

For fixed $J \, K$, every sufficiently large prime $q$ admits $K$ distinct integers $p$ with $p \/ q in J$. Fix any finite collection of these primes and select $K$ such fractions for each. The finitely many exceptional sets for those rational numbers have union of density zero. If a high cutoff $N$ outside that union is divisible by one of the primes, the $K$ corresponding multiples $p N \/ q$ are distinct integers in $C_N sect N J$. By the Chinese remainder theorem the density missed by the finite collection is $product_q \( 1 - 1 \/ q \)$. These products can be arbitrarily small by divergence of the sum of prime reciprocals. Thus the upper density of the stated failures is zero. The finite prime collection is fixed before $X$ tends to infinity.

For the reverse direction, fix a rational $rho in \( e \/ 2 \, e \/ \( 4 - e \) \)$ and put $v = 1 + 1 \/ rho$. Then $1 < 4 \/ v < e$. The weighted four-term split of $v \/ N$ gives many disjoint rows near $\( 4 \/ v \) N$ at almost all $N$. If $d = rho N$ is integral and missing from an optimum at $N + 1$, choose a row entirely present in that optimum. The band is strictly inside $\( N + 1 \, e \( N + 1 \) \)$ with fixed linear margins for large $N$. The term $N$ is absent by the cutoff, and $d$ is absent by assumption. Replacing the four terms of total $v \/ N$ by $N \, d$ gives a length-$k \( N + 1 \) - 2$ representation at $N$. When $Delta \( N \) = 1$ this is impossible. The same finite prime argument proves the assertion for $J'$. For $rho = 2$ the paper on step frequencies already constructs the needed rows of mass $3 \/ \( 2 N \)$ with all four denominators in $\( 2.6 N \, 2.70 N \)$. The prescribed conclusion at $2 N$ requires only that public result. #link("https://raw.githubusercontent.com/oakplank/mathematics/cae7d90a6cef6cac4d2cfeaffd84b0f25b869a59/erdos/295/successive-cutoffs/paper.md")[Four-term construction, §2]

== Nearly equal fractions of a prescribed weight
<nearly-equal-fractions-of-a-prescribed-weight>
#strong[Lemma.] Fix a positive rational $a = A \/ B$ in lowest terms, $h gt.eq 2$, $epsilon.alt > 0$, and $0 < gamma < log 3 - 1$. For almost every $n$ there are at least $\( log n \)^gamma$ pairwise disjoint sets of $h$ distinct integers $d$ such that

$ \| d \/ n - h \/ a \| < epsilon.alt \, #h(2em) sum_d 1 \/ d = a \/ n . $

Here almost every refers to natural density. The constants need not be uniform in any parameter.

The occurrence of close clusters of divisors of typical integers was studied by Maier and Tenenbaum and by Ford, Green and Koukoulopoulos. We need many disjoint rows with a prescribed exact reciprocal sum. #link("https://doi.org/10.1007/s00222-022-01177-y")[Earlier divisor-cluster estimates and references, Theorem 6]

=== Close ratios in a prescribed residue class
<close-ratios-in-a-prescribed-residue-class>
Fix $M gt.eq 2$, a unit $g med mod med M$, $delta > 0$, and a finite prime cutoff $Y$. Consider pairs $\( u \, v \)$ with $u v > 1$ squarefree, all its primes $> Y$ and coprime to $M$, $\| log \( v \/ u \) \| < delta$, and $v u^(- 1) equiv g med mod med M$. The set of multiples of the products $u v$ has density one. Either component may go in the numerator. We prove this claim before using it.

First drop the prescribed residue. Raouj, Stef and Tenenbaum prove that for any fixed $b > 1$ and $gamma' < log 3 - 1$, almost every $z$ has at least $\( log z \)^(gamma')$ pairs $\( u \, v \) = 1 \, med u v divides z \, med 1 < v \/ u < b$. In their Theorem 1.1 take a negative $alpha$ with $alpha + log 3 - 1 > gamma'$. The window $\( log z \)^alpha$ eventually fits the fixed logarithmic width and the exponent margin absorbs the normal fluctuation. Distinct coprime pairs give distinct ratios. #link("https://tenenb.perso.math.cnrs.fr/PPP/RST.pdf")[Raouj, Stef and Tenenbaum, #emph[Mesures quadratiques de la proximité des diviseurs], Theorem 1.1]

For squarefree products away from a fixed prime bound, remove the full part of an integer supported on primes $lt.eq B_0$, where $B_0$ exceeds $Y$ and every prime of $M$. Outside upper density at most $sum_(p lt.eq B_0) p^(- K - 1)$, that part has all exponents $lt.eq K$ and there are just finitely many scalings. For each such scaling the cofactor fails the preceding theorem on a set of density zero. Outside upper density at most $sum_(p > B_0) p^(- 2)$, the cofactor is squarefree. Let first $K$, then $B_0$ grow. This proves the claim with the residue condition dropped, for each fixed prime cutoff and arbitrarily narrow positive width.

In the independent prime model select each prime $p$ with probability $1 \/ p$, independently. A finite union of squarefree divisibility events has exactly the same probability as its natural density by the Chinese remainder theorem. For any set of integer moduli the lower density of its multiples is the limit of the densities of finite subunions, by the Davenport--Erdős theorem. Thus the uncoloured conclusion just proved gives probability one in the prime model. Conversely, a probability-one union of these squarefree events gives density one by finite subunions. We may intersect countably many probability-one events #strong[in the model]. In particular there are almost surely witnesses past every prime cutoff at width $delta \/ 4$. #link("https://www.renyi.hu/~p_erdos/1936-04.pdf")[Davenport and Erdős, #emph[On sequences of positive integers], Theorem 1(b)]

Group the primes coprime to $M$ in packets. Packet $j$ contains the $j$-th prime in each reduced residue class. Take one as the reference prime $p_j$. For fixed $M$, the prime number theorem in progressions with error $O_M \( x \/ log^2 x \)$ implies that every member lies in $p_j \( 1 + O_M \( 1 \/ log p_j \) \)$. Indeed bracketing $p_j$ at distances $C_M p_j \/ log p_j$ offsets the counting error for large enough fixed $C_M$. #link("https://kskedlaya.org/ant/chap-errorbounds2.html")[Kedlaya, #emph[Notes on analytic number theory], Theorem 10.11]

The sum of the probabilities of two or more selections in a packet is finite, bounded by $O_M \( sum_j p_j^(- 2) \)$. Almost surely only finitely many such packets occur. Also the expected total logarithmic spread of the occupied packets is $O_M \( sum_p 1 \/ \( p log p \) \) < oo$. The last sum converges by partial summation from $pi \( x \) lt.double x \/ log x$. Almost surely the spread in the tail of the sequence tends to zero.

Now expose only the counts of selected primes in each packet. In a sufficiently late uncoloured witness, replace each selected prime by its packet reference prime and keep its sign in the ratio. Each used packet is a singleton, and the change in the logarithm is bounded by the spread of the occupied tail. It follows that, for almost every sequence of counts, there are arbitrarily late nonempty rows of signed #strong[indices] supported on singleton packets with reference log ratio of absolute value $< delta \/ 2$. This event depends only on the counts. Choose an infinite sequence of disjoint such rows from these counts alone, for instance taking the first eligible finite row beyond the previous row's largest index.

Conditioned on these counts, the selected prime in each singleton packet is independent of those in the other packets. Its distribution is proportional to $1 \/ \( p - 1 \)$ for the packet members, so each residue has probability at least $1 \/ \( 2 phi \( M \) \)$ in a late packet. In each row condition on all choices except one. Multiplication by a fixed unit and, for a negative sign, inversion, are permutations of the units. Thus the conditional probability of any specified residue for the row is at least $1 \/ \( 2 phi \( M \) \)$. Disjoint rows are independent given the counts. Infinitely many rows attain $g$ almost surely. Restoring the primes changes the absolute log ratio by less than $delta \/ 2$ in the tail. This proves the residue claim by the finite-subunion argument.

In particular any #strong[finite] list of requested residues can be imposed using disjoint squarefree seeds on a density-one set of multiples. Induct on the list. For a fixed existing seed product $s_0$, almost every multiple $s_0 z$ has a new seed dividing $z$ and supported on primes greater than all primes of $s_0$. Use Davenport--Erdős to cover lower density arbitrarily close to one by finitely many of the earlier seed progressions. The finite argument applies on each of them. It avoids any need for a density bound uniform in the original seed.

=== A set of weights with an integral common numerator
<a-set-of-weights-with-an-integral-common-numerator>
For $h = 2$ take $c_1 = c_2 = 1$. For $h gt.eq 3$ choose a large odd $C$ and use

$ \( c_1 \, dots.h \, c_h \) = \( C \, C + 2 \, C + 1 \, dots.h \, C + 1 \) . $

Set $L = "lcm"_i c_i$ and $M = 2 A L$. There exist units $z_i med mod med M$ satisfying $sum_i c_i z_i = 0 med mod med M$. To see this, work at each prime power $p^e bar.v.double M$. At $p = 2$ exactly two coefficients are odd. At any odd $p$ at least two coefficients are units, since $C \, C + 1 \, C + 2$ are pairwise coprime for odd $C$. Choose the contributions of the unit coefficients modulo $p$ in cancelling pairs $1 \, - 1$ and, if their number is odd, one triple $1 \, 1 \, - 2$. For the nonunit coefficients take $z_i = 1$. For $p = 2$ use the cancelling pair. Adjust one unit coordinate to solve the equation modulo $p^e$, preserving its nonzero residue modulo $p$. Combine by the Chinese remainder theorem. In the two-term case $z_1 = 1 \, z_2 = - 1$ suffices. This choice also handles even $A$, odd $n$, and odd $h$.

Fix a small logarithmic width. For each $2 lt.eq i < h$, prescribe one close ratio of residue $z_i \/ z_1$ modulo $M$. For each unit $g med mod med M$, prescribe an additional close ratio of residue $z_h \/ \( g z_1 \)$. By the preceding argument these directed ratios can all be written as $b_j \/ a_j$ with pairwise disjoint nonempty prime supports for their products $a_j b_j$, avoiding all primes of $M$. Their joint seed $s_0 = product_j a_j b_j$ is squarefree. Set $t_1 = product_j a_j$. Each other template divisor, denoted $t_i$ or $t_(h \, g)$ according to its requested residue, is $t_1 b_j \/ a_j$. All are divisors of $s_0$, close to $t_1$. Among the first $h - 1$, the $c_i t_i$ are distinct: $t_i \/ t_j$, for two different choices, has a prime from a private support that occurs in no $c_i$. The same applies to a comparison with $t_1$.

Work now on a fixed progression $n = s_0 z$. At almost every $z$, the uncoloured theorem supplies at least $\( log z \)^(gamma')$ different coprime ratios $R = v \/ u$ within the chosen width, $u v divides z$, with $u v$ coprime to $M$. For this last restriction remove the full part over the finitely many primes of $M$, bounding their exponents by $K$ outside upper density $sum_(p divides M) p^(- K - 1)$. Apply the theorem at an exponent strictly between $gamma'$ and $log 3 - 1$ on the finitely many resulting scalings and let $K$ grow. Choose $gamma < gamma' < log 3 - 1$.

Let $g = v u^(- 1) med mod med M$. Use the $h$ integer weights

$ w_i = c_i t_i u quad \( 1 lt.eq i < h \) \, #h(2em) w_h = c_h t_(h \, g) v \, #h(2em) T = sum_i w_i . $

Each $w_i$ divides $L n$. Modulo $M$, the terms in $T$ are a common unit $t_1 u \/ z_1$ times the terms $c_i z_i$, so $A L divides T$. Thus

$ d_i = frac(B n T, A w_i) $

are positive integers whose reciprocal sum is exactly $A \/ \( B n \)$. By first choosing $C$ large enough and then the logarithmic width small enough, the ratios of largest to smallest weight can be made as close to one as desired. This puts all $d_i \/ n$ within $epsilon.alt$ of $h \/ a$. For $h = 2$ only the width is needed.

For fixed $g$, the first $h - 1$ coordinates $d_i \/ n$ are strictly increasing affine functions of $R$, and the last is a positive constant plus a positive constant divided by $R$. At most $h - 1$ ratios in that class can make the last weight equal to any earlier one. Remove them. A specified denominator meets at most $h phi \( M \)$ remaining rows, by injectivity for each coordinate and residue. Greedily taking a row and deleting all rows meeting it costs at most $h^2 phi \( M \)$ rows per selection. At large $n$ on this fixed progression the surviving disjoint family has size at least $\( log n \)^gamma$. Finally cover density arbitrarily near one by finitely many seed progressions as above. This proves the lemma.

#strong[Contributions and scope.] Jacob Branch directed the investigation. OpenAI Codex developed the exchange argument, arithmetic proof, and exact checks. The note relies on the earlier step-frequency paper and cited divisor estimates. Independent human review is pending. The unrestricted discrepancy question in #link("https://www.erdosproblems.com/295")[Erdős problem 295] remains open.
