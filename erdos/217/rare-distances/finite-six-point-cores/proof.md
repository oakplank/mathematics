# Four unrestricted additions to a finite six-point shape

Jacob Branch (@oakplank) · Research preprint · 30 November 2026

**Theorem.** A ten-point crescent can contain none of the 4,450 finite six-point patterns classified by Wang. Every six-point subset with at most six distances belongs to the 187 residual patterns. The seventh through tenth points may be anywhere in the Euclidean plane. [Classification and pinned data](../README.md)

## 1. Four unrestricted additions to a finite six-point shape

Wang classifies general-position six-point patterns with at most six distances into excluded patterns, a finite family $F$, and a residual family $U$. His nine-point proof forces a member of $F$ in a particular role. Here we test every member of $F$ as an arbitrary subset of ten. The four extra points may lie anywhere. The upstream input is Wang's six-point classification and the normalized coordinate tables in Vishaal Surya's pinned reproduction. [Wang, §§3–7](https://arxiv.org/html/2611.03688v1) · [Surya's reconstruction and fallback](https://github.com/Vishaal-Surya/erdos-217-n9-verification/blob/78fb7870802c6da5f182b194dbba3dbeab2bcc8e/NOTES/extension.md) · [Published file hashes](https://github.com/Vishaal-Surya/erdos-217-n9-verification/blob/78fb7870802c6da5f182b194dbba3dbeab2bcc8e/data/MANIFEST.md)

Each entry represents its coordinates and metric in a number field $K=\mathbb Q[t]/(q)$. A real root of the irreducible polynomial $q$ gives one real embedding of $K$. We matched all 4,450 pattern keys, including the six words resolved by the reproduction's E1 fallback. We checked irreducibility and recounted the real and positive-definite embeddings by rational Sturm tests. Of the 4,492 supplied factors, 374 have no real root, 239 have no positive-definite embedding, and 3,879 pass. Those last factors cover 3,845 words and 7,829 positive-definite embeddings. For each, the verifier checks every prescribed distance, all collinearities and all circle determinants on its six points. The upstream classification and completeness of its factor lists are inputs to this proof. [Table reader and geometry](inputs.py) · [Independent sign checks](audit.py)

Write $Q(v)=v^{\mathsf T}Hv$ for the squared norm in the supplied basis. The six anchors have $k=5$ or $6$ squared lengths. For an added point $x$, a spoke is a segment from $x$ to an anchor. Call its squared length old if it occurs among the anchors.

* With at least two old spokes, $x$ lies on two specified circles.
* With one old spoke and $k=5$, the five other spokes use at most four new values. Thus $x$ lies on a specified circle and a perpendicular bisector.
* In every remaining case there are two distinct pairs of equal spokes. Their bisectors meet at $x$. In particular, with $k=6$ and one old spoke, five spokes use at most three new values.

Distinct core segments have distinct perpendicular bisectors. Two pairs sharing an endpoint follow from uniqueness of reflection. For disjoint pairs with the same bisector, equal midpoints would give collinearity. Different midpoints give a unique point on the bisector equidistant from all four endpoints, hence a circle. These observations also cover a three-way equality among spokes. [Earlier candidate bound and bisector proof](../recovering-from-a-core.md)

Subtract two circle equations to obtain a line. The intersection templates give either one point in $K^2$ or

$$
x=m+t w,\qquad t^2=h,\qquad m,w\in K^2,\quad h\in K .
$$

The enumeration includes both roots and tangent circles. A tangent to a bisector can supply a single candidate. All four outside points are covered by this same list even if their coordinates generate different quadratic extensions. [Template equations](templates.py)

### Certifying the finite-field test

Choose a prime $p\equiv3\bmod4$ and a simple root of $q$ modulo $p$. The input denominators, the metric determinant, the triangle areas, and all differences between the core length values including zero must survive. Reduce the coordinates through this root. Each template root then has an image in $\mathbb F_{p^2}$, since its defining polynomial has degree at most two. For any particular completion, the reductions can be chosen consistently. To see this, start with the ring of core coefficients and invert the denominators used by its templates. Adjoin the finitely many square roots, integral over that ring. A prime above the chosen prime in the integral extension exists by lying-over. Its image sends each root to one of the roots we enumerate. We include complex candidates as well.

The following checks protect against accidental equalities after reduction.

1. If two bisectors become parallel, verify parallelism in $K$. If a quadratic discriminant vanishes, verify the double root in $K$. Otherwise try a different reduction. Each surviving template has at most one root above each of its images for a fixed common reduction. The nonzero direction $w$ stays nonzero.
2. An image at a core anchor can be omitted. The anchor's true squared distances satisfy the template because reduction separates all core values and zero. The preceding root check gives uniqueness.
3. Group other candidate occurrences by their residue coordinates. After the necessary distance-count test below, take a root of the first template as representative. Certify that it satisfies every extra defining equation of the other templates in the group. Each representative has an algebraic root above its chosen image, by splitting the quadratic at that prime. Thus in any common reduction the group describes at most one point. To remove a point for a collinearity or concyclicity with anchors, certify its incidence in the same way.
4. These equations are linear forms in $(x_1,x_2,Q(x),1)$. On a template they become $u+vt$. A double root has $t=0$. For $v=0$ test $u=0$. In the remaining case verify $u^2=hv^2$ in $K$, zero at the selected residue root and a nonzero residue slope. This identifies the correct root. Retry the reduction when a required identity fails.

For a partial set, more than nine different residues is impossible. With exactly nine, equality of residues must coincide with equality of actual lengths. The descending counts must fit capacities $9,8,\ldots,1$ in that order. With fewer residues, the partial count test permits arbitrary mergers. For a full set of 45 edges, the residue counts must be sums of disjoint groups partitioning the integers 1 through 9. This last test retains possible mergers of distinct exact lengths, including a nonzero length that reduces to zero. [Reduction, exact certificates and joins](sieve.py)

Join two candidates when their spokes, their connecting edge and the core pass the partial test. Any valid quadruple forms a clique, meaning all six pairs pass. Test its three-point subsets and then all 45 edges. A second join pairs its outer indices and inner indices without using the three-point filter. Both joins agree. Independent coordinate elimination solved all 2,523,420 template systems at the selected primes by substituting $x$ or $y$ into a quadratic. Its 4,630,419 individual roots agree template by template. A second range of primes reproduced the pool sizes, pair counts, triple counts and surviving template quadruples on every factor. [Independent elimination](audit.py) · [Per-factor certificates](factors.jsonl)

| Across the 3,879 factors | Surviving residue choices |
|---|---:|
| Single outside points | 234,415 |
| Pairs | 34,408 |
| Triples | 5,236 |
| Quadruples | 7 |

Only four factors reach the last line. All have six core lengths. A separate solver reconstructs each core from its equality word and exact squared lengths, then works directly in the real algebraic numbers. It intersects circles using both real square roots and intersects pairs of bisectors. It enumerates the four additions from the resulting pool and checks the full multiplicities and incidences. This calculation starts again from the core and tests all completions at that embedding.

| Six-point word | Defining polynomial, up to scale | Eligible real points per embedding | Ten-point completions |
|---|---|---|---:|
| 111221234315665 | $3t^2-48t+94$ | 42, 42 | 0 |
| 111231242534635 | $19t^2-90t+75$ | 57, 61 | 0 |
| 111231435652453 | $9t^2-48t+58$ | 35, 35 | 0 |
| 112231242534166 | $13t-22$ | 31 | 0 |

For the rational row, one ten-point candidate really does have multiplicities 1 through 9. Direct coordinate evaluation finds two collinear triples and two concyclic quadruples. This exercises the final incidence check on the exact target counts. [Real enumeration](../five-distance-cores/extend.py) · [Rational example and all incidences](controls.py)

For a strict comparison with the preceding reduction, take the following nine points in 60-degree axes with squared norm $x^2+xy+y^2$.

$$
(0,0),(7,0),(0,7),(7,-7),(11,2),(11,-5),(13,-11),(6,-11),(18,-5).
$$

They are in general position. Their partial counts are $9,7,5,4,3,3,3,2$, within the ten-point capacities. Seven of their 36 seven-subsets see seven lengths, and 29 see eight. There are no four opposite pairs about one center. No seven-subset has the normalized distance multiset of a seven-subset of Palásti's example. Yet the first six points have finite word 111231145236641. The new theorem excludes every tenth point. [Exact comparison](controls.py)


[Replay](replay.py) · [Release checks](../verification.md)
