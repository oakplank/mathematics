# Seven-point cores in the ten-point planar crescent problem

**Theorem (computer-assisted).** If ten points in the real plane form a crescent, every seven of them determine at least six distinct distances. Delete one endpoint of each of the three edges carrying the two rarest lengths. At least seven points remain. Any seven of these survivors determine **six or seven** distances.

A crescent has no three points on a line, no four on a circle, and one distance of each multiplicity from 1 to 9. Distances count unordered pairs. All three points outside the seven-point core can be anywhere in the plane. The theorem leaves both the six-distance and seven-distance cases open.

The calculation also classifies **all** seven-point sets in general position with at most five distances. None has four or fewer. At five distances there are fourteen isolated shapes up to similarity and two one-parameter families. Here a similarity can include a reflection. Both families have real general-position members. For example, use the squared norm $Q(x,y)=x^2+xy+y^2$. The points

$$
(0,0),\ (3,0),\ (0,3),\ (8,-4),\ (4,-8),\ (4,-5),\ (11,-4)
$$

have squared distances $9,21,48,57,93$. The two coordinate axes in this example meet at 60 degrees. Five is therefore sharp for seven general-position points on their own.

The computation uses Wang's distance-pattern method and compares with Vishaal Surya's independent implementation at nine points. Human review and priority assessment are pending. [Wang](https://arxiv.org/html/2611.03688v1) · [Surya's data and provenance](https://github.com/Vishaal-Surya/erdos-217-n9-verification/tree/78fb7870802c6da5f182b194dbba3dbeab2bcc8e) · [Release verification](../verification.md)

## 1. A complete set of seven-point patterns

A pattern records which edges have equal squared lengths. It assigns no numerical values. Start from one edge. Add one vertex at a time and try each existing label and the next unused label, up to five labels. At each size keep one representative under vertex permutation and label renaming. As in Wang's Procedure 3.3, group vertices by their sorted lists of pairs consisting of a global label frequency and a vertex's degree in that label. Try all permutations within tied groups and rename labels by first occurrence. Every actual set has an admissible deletion at the previous size, so this generates its pattern.

Apply four necessary local tests. Four equal spokes at one vertex put the four neighbors on one circle. Two circles with distinct centers meet in at most two points. For any segment, at most two other vertices lie on its perpendicular bisector. Finally a four-point set with equality in all three opposite-edge comparisons cannot be in general position. When two comparisons hold, the four points form a parallelogram in general position. Also, a point equidistant from the vertices of an equilateral triangle is its centroid. These last two facts give affine equations $\sum_i r_i p_i=0$ with $\sum_i r_i=0$. They imply the linear length equations $\sum_i r_i(D_{ij}-D_{i0})=0$, where $D_{ij}$ is a squared length. [Wang, Lemmas 2.3–2.5](https://arxiv.org/html/2611.03688v1#S2)

Write $z_0,\ldots,z_{k-1}$ for the positive, distinct label values and $D_{ii}=0$. The matrix

$$
G_{ij}=D_{0i}+D_{0j}-D_{ij},\qquad i,j>0
$$

has rank at most two. It is twice the Gram matrix of the vectors from point 0. Its three-by-three minors vanish. Form their integer coefficient rows in the basis of homogeneous cubic monomials in the labels. Add the linear length equations times every quadratic monomial. Full column rank modulo 101 proves full rank over the rationals. This excludes a pattern since the vector of evaluated cubic monomials is nonzero. A rank deficiency modulo 101 only retains a pattern.

For every survivor, recompute the matrix over the rationals and let its nullspace have column basis $K$. The cubic evaluation vector must lie in the span of $K$. For each $f=z_i$ and $f=z_i-z_j$, find all homogeneous quadratics $q$ for which the coefficient row of $fq$ kills $K$. At a realization $f\ne0$, so $q=0$. Impose all rows $z_jq$ on the same nullspace. Repeat until its dimension stops decreasing. A zero-dimensional nullspace excludes the pattern. All divisions and kernel calculations here are rational. This uses Wang's cancellation principle at degree three. [Pattern enumeration](patterns.cpp) · [Exact cubic reduction](relations.py) · [Wang, Lemma 4.1](https://arxiv.org/html/2611.03688v1#S4.SS1)

| Stage | At most four labels | At most five labels |
|---|---:|---:|
| Local six-point patterns | 19,213 | 186,125 |
| Survive the first cubic rank test | 1,498 | 64,257 |
| Survive exact cubic cancellation | 9 | 294 |
| Seven-point patterns with every six-point deletion retained | 0 | 17 |

The last row imposes the same label equalities wherever two subsets overlap. The primary enumerator tries every new star on every surviving six-point representative and checks all six other deletions. An independent join starts with two six-point patterns, identifies an ordered common five-point subset, tries every compatible identification of new labels, and assigns the edge between the two extra points. It tests every deletion. Both methods give the same 17 seven-point classes.

The exact set of 186,125 local classes also agrees with the five-or-fewer-label slice of Surya's public 625,472-class file. In the stronger published quartic tables, this slice has 210 finite-family patterns, nine residual five-label patterns and three residual four-label patterns. Joining **both** tables gives 15 seven-point patterns. They include all ten realizable equality patterns found below. Joining the three four-label residuals at four labels gives none. The proof also works from the independently generated 294 patterns alone. Lan and Wei previously classified all 42 unrestricted planar seven-point four-distance shapes. Our general-position exclusion gives a separate arithmetic check on that branch. [Public finite and residual tables](https://github.com/Vishaal-Surya/erdos-217-n9-verification/tree/78fb7870802c6da5f182b194dbba3dbeab2bcc8e/data) · [Independent join](audit.py) · [Lan and Wei](https://www.mathnet.ru/eng/mzm10172)

## 2. Realize the 17 patterns

Normalize $z_0=1$. Let $Y$ be the cubic evaluation vector in lexicographic monomial order. Row-reduce $K^{\mathsf T}$ over the rationals. Its pivot entries of $Y$ are free coefficients for the row span. The first is $z_0^3=1$. The first five entries of $Y$ are $1,z_1,z_2,z_3,z_4$. Express these entries using the pivots within those five. Every later pivot is a known product of three of these label expressions. Substitute these products and impose $Y_{abc}=z_a z_b z_c$ on every column. This leaves at most two variables for each of the 17 patterns.

To verify the actual plane geometry, take points 0, 1 and 2 as anchors. Put

$$
A=2D_{01},\quad B=D_{01}+D_{02}-D_{12},\quad C=2D_{02},\quad
\Delta=AC-B^2.
$$

Use $U_i=D_{01}+D_{0i}-D_{1i}$, $V_i=D_{02}+D_{0i}-D_{2i}$. Require positive, distinct lengths and $\Delta>0$. For every edge with $u=U_i-U_j$ and $v=V_i-V_j$, require

$$
Cu^2-2Buv+Av^2=2\Delta D_{ij}.
$$

Inverting the two-anchor Gram matrix proves sufficiency. Coordinates $(U_i,V_i)$ are an invertible linear image of the original plane. Check collinearity on these coordinates and concyclicity by the four-by-four determinant with rows $(1,U_i,V_i,D_{0i})$. In the last column, $D_{0i}$ is the original squared norm about point 0. [Equations and incidence tests](cores.py)

In one variable, take the polynomial gcd of all nonzero equality constraints. Every candidate root is checked against all equations, length inequalities and incidence determinants. The two constant tuples both fail general position. The two-variable cases are rows 3 and 7. In each case one equality is a nonzero constant times the conic in the next section, and every other equality is a multiple of it. This also rules out isolated solutions off those conics.

The row numbers below refer to the one-based order of the [17 encoded patterns](core-patterns.txt). Decode each integer in base eight, one digit per edge, in increasing order of the larger vertex index and then the smaller. Digits 1 through 5 give the five labels in the order used here.

| Row | Five normalized squared lengths | Equation for $u$ | Admissible roots | Individual outside points per root |
|---:|---|---|---:|---:|
| 1 | $1,3,u,(u+3)/2,(u+1)/2$ | $u^2-12u+3=0$ | 2 | 6 |
| 4 | $1,u,2u,3u,6u-1$ | $3u^2-6u+1=0$ | 2 | 12 |
| 5 | $1,1/3,u,(3u+1)/9,u+1/3$ | $9u^2-21u+4=0$ | 2 | 9 |
| 8 | $1,3,u,9-u,9$ | $u^2-9u+12=0$ | 2 | 9 |
| 9 | $1,3,u,2u,3u$ | $u^2-6u+3=0$ | 2 | 9 |
| 12 | $1,3,u,u+1,2u-1$ | $u^2-7u+4=0$ | 2 | 5 |
| 13 | $1,u,2,3,6-u$ | $u^2-6u+3=0$ | 2 | 13 |
| 15 | $1,u,3-2u,u-1,3u-4$ | $3u^2-5u+1=0$ | 1 | 10 |

These eight patterns yield fifteen normalized tuples. The two tuples of row 8 give the same shape after relabeling and rescaling. To check similarity, divide the lengths by their minimum and compare their exact ratios. For matching ratios, compare the lexicographically least word of numerical distance ranks over all $7!$ vertex orders. The resulting count is fourteen. Rows 2, 6, 10, 11, 14, 16 and 17 have no real general-position realization.

## 3. Add three arbitrary points to an isolated shape

Call a spoke from a new point to a core vertex *old* if its length already occurs inside the core. At most four new distance values are available. If at least two spokes are old, the point is an intersection of two specified circles. Try every pair of centers, both radii from the five old lengths and both intersections. If at most one spoke is old, at least six spokes use at most four new values. This gives two different pairs of equal spokes. The point lies at the intersection of their perpendicular bisectors.

Two distinct segments in a general-position core have distinct perpendicular bisectors. For segments sharing an endpoint, reflection would force the other endpoints to coincide. For disjoint segments with a common bisector, write the two pairs as $(a,\pm b),(c,\pm d)$. If $a=c$, all four points are collinear. Otherwise one point on the axis is equidistant from all four. Parallel distinct bisectors have no intersection.

These two constructions cover every real placement, including points outside the coordinate field of the core. At most $2\binom72 5^2+\binom{21}{2}=1,260$ positions occur before duplicate and incidence checks. Discard a partial set if its sorted counts cannot fit distinct capacities from 1 through 9. The last table column gives the remaining positions. Check every triple from the same list, including the three interpoint distances. None gives a general-position ten-point crescent. The arithmetic uses exact real algebraic numbers. The numeric approximation printed beside a defining polynomial in the log is for display. [Fixed-core verifier](extend.py)

## 4. All real parameters in two flexible families

For row 3 the palette is $(1,u,v,u+v,2u+2v-1)$ and

$$
u^2-uv-2u+v^2-2v+1=0.
$$

Set $h=t^2-t+1$. Substituting $v=1+tu$ gives $u(hu-3)=0$. Since $u>0$, every admissible point on the curve has $u=3/h,\ v=1+tu$ for a finite real $t$.

For row 7 the palette is $(1,u,v,u+1,2u-v+2)$ and $(u-v)^2-u-2v+1=0$. Taking $t=u-v$ gives $u=(t+1)^2/3,\ v=h/3$, again covering every real solution.

In both patterns vertices 0, 1 and 2 form a unit equilateral triangle. Use the 60-degree axes through these vertices. Subtracting the three squared-distance equations expresses every coordinate linearly in $u,v$. A common scale clears denominators. The seven coordinates and their five squared lengths are then polynomials in $t$ over the rationals. The verifier checks all 21 identities as polynomials. At $t=3$, each family has seven distinct general-position points. The explicit integer example above belongs to row 7. The general-position conditions remove only finitely many parameters on each curve. [Parametrizations](families.py)

The five core multiplicities sort to $(3,3,5,5,5)$ and $(3,4,4,5,5)$, respectively. Thus the unique distance in a putative ten-point crescent is absent from the core. At least two of the three outside points have **no spoke of the unique length** to the core. Only three new lengths can occur among the fourteen spokes of these two points combined.

For either of these two points, three old spokes determine the point by subtracting three circle equations. Otherwise five or more spokes use at most three new values, giving two distinct perpendicular bisectors. Both constructions solve two linear equations. Generate every such rational function $p(t)=(X(t)/W(t),Y(t)/W(t))$. In the old-spoke construction, check one original circle equation as well. A chosen pair of equations that actually determines a point has nonzero determinant at that realization.

### Exact treatment of exceptional parameters

For each candidate write its seven spoke squares over the common denominator $W^2$. The five old squares have the same denominator after scaling their numerators. There are two possibilities.

1. If the required circle equation has a nonzero polynomial numerator, factor it. The construction can work only at the roots of one of its irreducible factors.
2. If that equation is an identity, or the construction used bisectors, compare the spoke numerators with each other and with the five old numerators. Away from the roots of the nonzero pairwise differences, the equality pattern is constant. Test that pattern and every irreducible factor where an equality can change.

At a factor $q$, compute in the exact field $\mathbb Q[t]/(q)$. Reject a zero denominator. Test the core and star incidences, counts and distinct lengths. An identity of polynomials holds at every admissible parameter. A nonidentity can hold only at roots of its irreducible factors. Reducing modulo $q$ tests equality simultaneously at all its roots. A factor with no real root may be retained without weakening an exclusion.

Join two surviving stars. Among their 35 edges to and within the core there are at most eight lengths, since the unique length is absent. The 36th edge joins the two outside points. It may have any length. Check all 36 edges and the nine-point general-position conditions. For two candidates that vary with $t$, include the factors of every new difference between the 36 squared lengths. This includes factors where two old lengths of the **nine-point** set merge. Combine specialized candidates and the still-defined generic candidates at each retained factor. Identically forbidden incidences exclude the entire corresponding candidate, and a zero denominator from one choice of anchors cannot exclude a point obtained from another valid choice.

| Exact extension stage | Row 3 | Row 7 |
|---|---:|---:|
| Single-star candidates valid for generic parameters | 5 | 9 |
| Factors retained at the single-star stage | 34 | 16 |
| Nine-point candidates valid for generic parameters | 0 | 6 |
| Parameter factors with a retained nine-point candidate | 10 | 20 |
| Nine-point candidate and factor pairs | 28 | 166 |
| Distinct last-point candidates, summed over those pairs | 1,116 | 9,496 |
| Ten-point crescents | 0 | 0 |

Every surviving nine-point set has eight or nine lengths. With nine lengths, all final spokes are old, so the first three noncollinear centers suffice. With eight lengths, consider the first five centers. Either three spokes are old, or at least three spokes have the only new length. In the latter case two distinct bisectors determine the point. At every candidate test all 45 edge counts and all necessary incidences.

For the six nine-point families that persist on row 7, make the same final-point constructions as rational functions of $t$. Factor the required circle polynomial or the nonzero differences of squared lengths, as at the single-star stage. The 36,665 parameter-factor visits returned zero solutions. Parameters where nine-point lengths merge were already covered separately. Reversing the anchor order gave 34,876 visits with different circles and bisectors, again with zero solutions. This closes both continuous families and proves the theorem. [Family verifier](families.py) · [Full replay log](../verification.md)

## Replay and scope

Run `python -B replay.py` from this folder with Python 3.10 or newer, GNU C++ with C++14 support, and `python-flint==0.9.0`. On the tested Windows machine use `py -3.13 -B replay.py`. Install the package in the Python environment that runs the verifier. The public-data audit checks SHA-256 digests at a fixed commit and caches its three small downloads. The independent classification and geometric proof can also run offline with `--skip-public`. [Replay](replay.py) · [Audit and pinned hashes](audit.py)

The coordinate controls recover every omitted vertex of Palásti's eight-point example. For the two flexible families, a second search starts from exact coordinates at the unused rational parameters $17/11$ and $11/5$ and at **every real root** of a factor with a surviving nine-point pair. Its circle intersections allow arbitrary real algebraic additions. Across 6 and 22 parameter checks, respectively, it recovered the same qualified single-point sets and again found zero ten-point completions. [Palásti example in Burt et al., Figure 1](https://arxiv.org/pdf/1509.07220#page=2) · [Coordinate checks](audit.py)

Wang's theorem concerns nine points. His paper and source archive provide the written procedures and tables. The public machine-readable data used for comparison come from Surya's reproduction. Neither input supplies a forced finite six-point core at ten. The present computation excludes every seven-point core with at most five distances and places no restriction on its three-point completion. The [next stage](../six-distance-cores/proof.md) treats the six-distance case.

Jacob Branch directed the work. OpenAI Codex derived the seven-point classification and extension checks.
