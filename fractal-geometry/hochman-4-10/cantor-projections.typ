#set document(title: "Zero-length projections of independent Cantor sets", author: "Jacob Branch", keywords: ("Cantor sets", "Lebesgue measure", "projections", "digit sets"))
#set page(paper: "us-letter", margin: (x: 0.93in, top: 0.85in, bottom: 0.80in), numbering: "1", number-align: center)
#set text(font: "Libertinus Serif", size: 12pt)
#set par(justify: true, leading: 0.64em, spacing: 0.76em)
#show heading.where(level: 1): set text(size: 16pt)
#show link: set text(fill: rgb("#264f65"))
#let ref(url, label) = link(url, label)
#let small(body) = text(size: 9.6pt, body)

#align(center)[
  #text(size: 22pt, weight: "bold")[Zero-length projections of\
  independent Cantor sets]
  #v(5pt)
  Jacob Branch (\@oakplank)\
  #small[Research preprint · 1 December 2026]
]
#v(7pt)
*Abstract.* The sum of the middle-thirds Cantor set and a scaled middle-fourths Cantor set has zero Lebesgue measure for a dense $G_delta$ set of positive scales. Its Hausdorff dimension is one at every positive scale. We prove the length assertion by showing that every point in the sum misses the same interval modulo one at infinitely many frequencies. For initial blocks of digits in two independent integer bases, we give the exact threshold between this construction and a finite union of intervals at every scale. The example answers Hochman's ICM Problem 4.10 negatively and supplies the scaled null support suggested by Nazarov, Peres and Shmerkin. The length at the prescribed unscaled value remains open.

= 1. The two Cantor sets

For integers $p>=2$ and $1<=d<p$, let
$ K_(p,d)=lr({sum_(i>=1) a_i p^(-i) : a_i in {0,dots,d}}), quad s=d/(p-1). $
The convex hull is $[0,s]$. In the binary-digit case, $C_(1/p)=(p-1)K_(p,1)$ is the central Cantor set in $[0,1]$ with contraction ratio $1/p$. Two bases $p,q$ are *multiplicatively independent* when no positive power of one equals a positive power of the other. Equivalently, $log p/log q$ is irrational.

*Theorem 1.* Let $p,q$ be multiplicatively independent. For the sets $K=K_(p,d)$ and $L=K_(q,e)$, put $s=d/(p-1)$ and $t=e/(q-1)$.

+ If $s+t<1$, the positive scales $lambda$ with $|K+lambda L|=0$ form a dense $G_delta$.
+ If $s+t>=1$, then $K+lambda L$ is a finite union of nondegenerate closed intervals for every $lambda>0$.

Here $|dot|$ denotes Lebesgue measure. A dense $G_delta$ is an intersection of countably many dense open sets. For $p=3,q=4,d=e=1$ one has $s+t=5/6$. The change of scale $lambda=3 Lambda/2$ gives the assertion for $C_(1/3)+Lambda C_(1/4)$. By the dimension theorem of Peres and Shmerkin, the dimension is $min(1,log_3 2+log_4 2)=1$ for every $Lambda>0$ [1].

#pagebreak()
= 2. A missing interval in every shifted digit expansion

Choose $epsilon>0$ so that $c=s+t+epsilon t<1$. For each $N>=1$ define
$ U_N = union_(k>=N,m>=1) lr(( q^m/p^k, (q^m+epsilon)/p^k )). $
Irrationality of $log_q p$ makes the numbers $q^m/p^k$ dense in the positive line even with $k,m$ arbitrarily large. This follows by taking logarithms and using density of the fractional parts of $k log_q p$. Thus $U_N$ is open and dense. Each scale in $⋂_N U_N$ has infinitely many exponents $k$ such that
$ 0 < p^k lambda-q^m < epsilon $
for some $m$. Fix one such scale. For any $x in K$, the integer part of its shifted expansion leaves a tail in $[0,s]$. In symbols $p^k x in ZZ+K$. Similarly $q^m y in ZZ+L$ for every $y in L$. Since $0<=y<=t$, the decomposition
$ p^k(x+lambda y)=p^k x+q^m y+(p^k lambda-q^m)y $
shows that the fractional part always lies in $[0,c]$. The interval $(c,1)$ is missed by every point of the sum at each of the selected frequencies.

*Lemma.* If $F$ is bounded, measurable and has positive length, and $J$ is an open subinterval of the unit circle, then
$ lim_(T->infinity) integral_F bold(1)_J (lr({T z})) dif z=|F| |J|. $
Here the braces denote fractional part. For an interval $F$, integration over the complete periods of length $1/T$ leaves two end pieces of total length at most $2/T$. This proves the formula for a finite union of intervals. Approximating a bounded measurable set in symmetric-difference measure proves the lemma.

Apply the lemma at $T=p^k$ and $J=(c,1)$. The integral vanishes at every selected frequency, so $|K+lambda L|=0$. Finally, $K+lambda L$ moves by at most $t |lambda-lambda'|$ in Hausdorff distance when the scale changes to $lambda'$. By outer regularity its measure is upper semicontinuous. Hence its entire zero set is $G_delta$. It contains the dense set constructed above.

*The other side of the threshold.* Arrange all the weights $p^(-i)$ with $d$ copies and $lambda q^(-j)$ with $e$ copies in decreasing order. Their subsums are exactly $K+lambda L$. For every sufficiently small weight $w$, the largest strictly smaller weight in the first progression is at least $w/p$. That progression contributes at least $s w$ strictly below $w$. The second contributes at least $t w$. If $s+t>=1$, each term in a sufficiently late tail is at most the sum of all later terms. Every target from zero to the total tail sum has a greedy expansion. Include the current term whenever the remaining target exceeds the sum of later terms. The remaining target stays between zero and that later sum, which tends to zero. The finitely many initial choices give the asserted finite union [6].

#pagebreak()
= 3. Consequences for projections and slices

*A prescribed product.* Multiplication by $p$ modulo one maps $K_(p,d)$ onto itself when $d<p-1$. One digit is removed, and any point has a preimage obtained by adding a leading zero. Thus $K_(3,1)$ and $K_(4,1)$ are compact invariant sets for the two integer maps in Hochman's Problem 4.10 [2]. Their product has dimension $log_3 2+log_4 2>1$. Orthogonal projection onto the line spanned by $(1,lambda)$ has the same length-zero property as the linear map $(x,y) mapsto x+lambda y$, since they differ by a nonzero scale and an isometry. Theorem 1 gives a non-axis projection of zero length.

For the normalized product, the intercepts of lines $x+Lambda y=u$ meeting the product form exactly $C_(1/3)+Lambda C_(1/4)$. At each exceptional $Lambda$ even the lines meeting it at one point have a null set of intercepts. The conjecture for every non-axis direction in Peres and Shmerkin, §5(4), would require a positive-measure set of intercepts with slices of dimension $log_3 2+log_4 2-1$ [1].

*How large is the set of scales?* Theorem E of Shmerkin and Solomyak gives Hausdorff dimension zero for the scales at which these supercritical Cantor sums have zero length [4]. Theorem 1 also gives packing dimension one in every open interval. Indeed, a countable cover by sets of upper box dimension uniformly below one is meagre there, whereas a dense $G_delta$ is comeagre. The normalized scale $Lambda=1$ corresponds to digit scale $lambda=3/2$. The argument determines neither this length nor the length at digit scale $1$.

*Examples with dimension arbitrarily close to two.* Fix any two independent integer multipliers $p,q$. For large $n$ put $P=p^n$, $Q=q^n$. In base $P$, allow the digits from zero through $floor((P-2)/2)$, and in base $Q$ do the same. The two hull lengths have sum strictly below one. The two dimensions tend individually to one as $n$ tends to infinity.

Make each compact set invariant under its original multiplier by taking its images under the first $n$ cyclic iterates modulo one. The union is invariant because removing $n$ digits maps the original set onto itself. Equivalently these are finitely many cyclic shifts of the block digit expansions. Each shifted set is included in a finite union of affine copies of the original, with linear factor $p^i$ or $q^j$. For every pair of shifts the scales producing null sums contain a rescaled dense $G_delta$ by Theorem 1. Their finite intersection works for both invariant unions, which retain the original dimensions. Compactness modulo one also follows directly from the finite union of the compact digit cylinders. In fact each shifted set stays below one since its digit sequence contains one constrained digit block in every period of $n$.

#pagebreak()
= 4. Relation to earlier work

Nazarov, Peres and Shmerkin proved singularity of the natural convolution at a dense set of scales for independent Pisot reciprocals. Their Lemma 4.2 gives the near resonances. Their final section distinguishes singularity of this distribution from zero length of its support [3]. A singular distribution can have a full interval as its support. The proof above uses a gap valid for every point of the support.

Miwa obtained the same digit-width threshold for a radial interior problem and used a related digit-shift obstruction [5]. The upper side of the threshold is a classical subsum or thickness argument [6]. The earlier *Two bases* note records the change of scale and a related lattice identity [7]. The proof of Erdős 125 by Tsoukalas and coauthors uses a lower-digit gap to control the density of an integer sum [8]. Here the absolute error $|p^k lambda-q^m|$ bounds the error uniformly for real points in both Cantor sets. These antecedents supply the two ingredients of the proof.

*Research and verification.* Jacob Branch (\@oakplank) directed the research. OpenAI Codex derived the argument and ran the checks. A separate Codex review checked the statements against the original questions, the measure argument, and the threshold. The theorem has an elementary proof and requires no numerical computation. The accompanying Lean proof checks that the zero-length scales form a dense $G_delta$, including for the normalized Cantor sets. Section 3 uses the classical dimension theorem [1] to obtain the counterexample. Independent human review is pending.

#v(2pt)
*References*

#set text(size: 10pt)
#set par(leading: 0.50em, spacing: 0.58em)
[1] Y. Peres and P. Shmerkin, #ref("https://arxiv.org/abs/0705.2628", [*Resonance between Cantor sets*]), Ergodic Theory Dynam. Systems 29 (2009), 201–221. Theorem 2 and §5(4).

[2] M. Hochman, #ref("https://math.huji.ac.il/~mhochman/preprints/icm-4.pdf#page=19", [*Dimension theory of self-similar sets and measures*]), Proc. ICM 2018. Problem 4.10.

[3] F. Nazarov, Y. Peres and P. Shmerkin, #ref("https://arxiv.org/abs/0905.3850", [*Convolutions of Cantor measures without resonance*]), Israel J. Math. 187 (2012), 93–116. Lemma 4.2 and §5.

[4] P. Shmerkin and B. Solomyak, #ref("https://arxiv.org/abs/1406.0204", [*Absolute continuity of self-similar measures, their projections and convolutions*]), Trans. Amer. Math. Soc. 368 (2016), 5125–5151. Theorem E.

[5] Y. Miwa, #ref("https://arxiv.org/abs/2609.03400", [*A thickness boundary and modular obstructions for two-set radial projections*]), 2026. Theorem 1.1 and §§2–4.

[6] R. Anisca and M. Ilie, #ref("https://doi.org/10.4153/CMB-2001-002-8", [*A technique of studying sums of central Cantor sets*]), Canad. Math. Bull. 44 (2001), 12–18. Theorem 1.

[7] MrlyProd, #ref("https://mrly.net/research/notes/cobham/", [*Two bases*]), Object S. Resonance normalization and the lattice length identity.

[8] G. Tsoukalas et al., #ref("https://arxiv.org/abs/2605.22763", [*Advancing mathematics research with AI-driven formal proof search*]), 2026. Appendix B.4.
