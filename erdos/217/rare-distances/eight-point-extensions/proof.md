# Any six distances cover at most 25 pairs on eight vertices

**Computer-assisted theorem.** Choose any eight vertices of a ten-point planar crescent. For any six squared lengths, at least three of the 28 pairs have a squared length outside those six. Equivalently, deleting any two pairs still leaves at least seven distinct squared lengths.

A ten-point planar crescent has no three collinear points, no four concyclic points, and nine distances with multiplicities $1,\ldots,9$. The theorem allows both exterior points anywhere in the real plane and imposes no global multiplicity on either deleted pair. The existence of a ten-point crescent remains open in this work.

## Reduction to six words

Suppose six lengths cover at least 26 pairs. The earlier seven-point theorem shows that exactly two pairs lie outside these lengths. Those two pairs are disjoint. Otherwise deleting a common endpoint, or the endpoint of the only exception, would leave seven vertices using at most six lengths. At least six ordinary lengths must actually occur, since removing an endpoint of one exception leaves at most one exceptional pair on seven vertices. The two exceptional lengths may agree. [Seven-point theorem](../six-distance-cores/proof.md)

The earlier finite six-point exclusion permits the marked-edge enumerators to restrict every six-vertex subset with at most six lengths to 187 residual equality patterns. One enumerator grows a word by a vertex. The other joins two vertex deletions. This replay compares their saved eight-vertex outputs after canonical relabeling. They agree on all 426 marked classes. Affine identities or cubic Gram relations discard 372. The exact rational cubic reduction on the remaining 54 gives 21 zero kernels, 27 kernels of dimension one or two and six larger kernels. Here dimension refers to a vector space of cubic evaluations. [Six-point exclusion](../finite-six-point-cores/proof.md) · [First enumeration](../eight-point-patterns/marked.cpp) · [Second enumeration](../eight-point-patterns/marked_join.py)

The replay rechecks the finite cases in their number fields, including all real embeddings and both arbitrary exterior points. They give 26 real normalized length tuples and zero completions. The six larger kernels are the following words. A word lists the labels on the edges $01,02,\ldots,07,12,\ldots,67$. Equal digits represent exactly equal lengths. The digits are names, independent of the global multiplicities. [Finite verifier](../eight-point-patterns/marked_eight.py) · [Replay](../verification.md)

| Word | Locus | Generic eligible ninth points | Exceptional factors checked for pairs | Ten-point completions |
|---|---|---:|---:|---:|
| $\mathtt{1231124321142514254152637738}$ | Conic A | 2 | 8 | 0 |
| $\mathtt{1231124541245161252142752368}$ | Conic B | 0 | 8 | 0 |
| $\mathtt{1231144341225544552152637738}$ | Four collinear vertices | 0 | — | 0 |
| $\mathtt{1231214351415142255245673378}$ | Conic C | 0 | 0 | 0 |
| $\mathtt{1231234341452642462436743158}$ | Conic D | 2 | 17 | 0 |
| $\mathtt{1231424521662161264142746648}$ | Quadric | 0 | Finite elimination below | 0 |

An eligible ninth point preserves general position. Its partial multiplicities can be assigned to the nine final capacities. This condition is necessary for a ten-point completion. The exceptional-factor counts include polynomials with no real roots.

## Recover the coordinates

Scale the squared length $D_{01}$ to one. In every word $0,1,4$ form an equilateral triangle. Use coordinates with squared norm $N(a,b)=a^2+ab+b^2$, so their positions are $(0,0),(1,0),(0,1)$. Subtracting the three squared-distance equations locates any point with respective squared distances $r,s,t$ at

$$
 \left(\frac{1+r-2s+t}{3},\frac{1+r+s-2t}{3}\right).
$$

We recompute the rational cubic kernel for each word. The first eight monomials, after normalization, are the eight squared lengths. Row reduction expresses them as affine functions of two or three variables. Replacing each pivot monomial by its product of lengths gives polynomial equations. In every case one equation is a nonzero scalar multiple of the displayed quadratic for the family, and all the other equations are divisible by it. The coordinates from the formula above give all 28 prescribed squared lengths modulo this quadratic. General position still requires nonzero line and circle determinants and distinct length labels. [Kernel and coordinate check](core.py) · [Cubic relations](../five-distance-cores/relations.py)

For the third word write $F=x^2-xy-2x+y^2-2y+1$. All four triple determinants on vertices $4,5,6,7$ vanish modulo $F$. There is also a distance-only proof. The three squared side lengths $a,b,c$ of triangle $456$ are $x-y+2,y,3x$. Then $16\,\mathrm{area}(456)^2=4ab-(a+b-c)^2=-4F$. This excludes every real parameter.

## The four viable conics

The normalized second and third lengths are $x,y$. The following charts cover every admissible real point.

| Conic | Equation | Parameter |
|---|---|---|
| A and B | $x^2-xy-2x+y^2-2y+1=0$ | Let $w=t^2-t+1$. Then $x=3/w,\ y=1+tx$. |
| C | $(x-y)^2-2x-y+1=0$ | Let $t=x-y$. Then $x=(t^2+t+1)/3,\ y=(t-1)^2/3$. |
| D | $13x^2-5xy-12x+y^2+3=0$ | Let $w=t^2-5t+13$. Then $x=1+3(t-3)/w,\ y=1+t(x-1)$. |

For A and B the omitted vertical line has $x=0$, a zero squared length. For D the omitted vertical line has $x=1$, which repeats the first length. Both quadratic denominators are positive on the real line. The formula for C uses a constant denominator.

An exterior point has eight spokes to the core. Eight labels already occur, so at most one new length is available. Four spokes of that length would put four core vertices on a circle. Thus at least five spokes have old lengths. Nine triples suffice to cover all five-element choices of endpoints. For each of these triples and each assignment of old radii, subtract two pairs of circle equations. The resulting linear system gives a rational candidate point. Its determinant is nonzero on every admissible core because the three centers are noncollinear.

Substitution into the first circle gives a polynomial in the parameter after clearing denominators. A nonzero polynomial restricts the candidate to its irreducible factors. When this polynomial vanishes identically, the point is a rational function of the parameter. If the generic multiplicities fail, a new admissible specialization requires two distinct squared-distance polynomials to agree. With at least ten distinct values, it suffices to test pairs among any ten. With fewer, test every pair. An identically vanishing incidence determinant excludes the candidate throughout its chart.

For a pair of generic candidates, run the same test on all 45 squared distances, including the edge joining the two exterior points. At each exceptional factor, evaluate the generic points and the special candidates in the quotient field, deduplicate, and test every pair. The replay lists each factor, its number of real roots and the eligible point count. At other admissible parameters only the listed generic formulas need to be tested for validity. [Three-circle calculation](conics.py) · [Event tables](../verification.md)

The independent calculation starts with two centers and their old radii. It expresses the added point by its signed height on the common chord and solves for that height from another old spoke. It tests the height squared against the two-circle discriminant. It compares every distinct pair of distance polynomials at exceptional values and recovers the same pools. Direct chord reconstruction also checks every retained factor and two separate rational parameters per conic. [Symbolic chord audit](chords.py)

## The quadric in the coordinates of vertex 3

Its normalized palette is

$$
 1,\ x,\ y,\ z,\ 2x-y+2,\ x-y+z+1,\ -y+2z+2,\ 2x-y+2z
$$

with $x^2-xy-xz-x+y^2-yz-y+z^2-z+1=0$. Write vertex 3 as $(u,v)$ in the equilateral frame. The full core is

$$
\begin{array}{c|rrrrrrrr}
i&0&1&2&3&4&5&6&7\\ \hline
P_i&(0,0)&(1,0)&(u-1,v)&(u,v)&(0,1)&(u,v-1)&(u+v-1,1-u)&(1-v,u+v-1).
\end{array}
$$

It consists of four opposite pairs with common midpoint $(u/2,v/2)$. The verifier checks both polynomial compositions between this chart and the normalized quadric. There is no variable denominator or omitted direction. Degenerate parameters fail the usual coordinate or length tests. [Surface chart](surface.py)

Every five core vertices contain one of the eight equilateral triangles. Enumerating the permutations of the eight vertices gives 48 that preserve the equality word up to a permutation of labels. They act transitively on the eight triangles. Therefore any eligible exterior point has three old spokes on a triangle that can be relabeled $014$. The second exterior point may use a different triangle.

**First elimination.** Try all $8^3=512$ ordered old radii on $014$. The coordinate formula gives the exterior point as a polynomial in $u,v$. Factor the first circle residual over $\mathbb Q$. If it vanishes identically, obtain the first curve factors from a required distance coincidence. Discard a curve factor $h$ only when it forces a forbidden incidence or length equality, or a required condition is impossible on it.

On $h=0$, reduce the spoke values modulo $h$. Take any two that are distinct from each other and all eight old values. At a valid specialization one of them must become old or the two must become equal. This gives 17 alternative polynomial equations. Impose this requirement for every such pair. With at most one new value but excessive generic multiplicities, the remaining possible change is a merger of the new value with an old one. These tests leave zero continuous eligible branches and 399 curve-factor visits requiring finite intersection.

For each required group of alternatives, take the resultant of $h$ with each alternative, eliminating $v$. Any solution's $u$ must annul one of these univariate polynomials. Intersect the sets of irreducible factors across required groups. Repeat after exchanging $u,v$. A curve depending on just the retained coordinate supplies its own univariate bound. Thus vertical and horizontal components are covered. The resulting 14,391 pairs of coordinate polynomials bound all possible parameter points. Spurious Cartesian combinations are removed by direct substitution.

For irreducibles $A(u),B(v)$, work in $\mathbb Q[u,v]/(A,B)$. The basis $u^iv^j$, with exponents below the respective degrees, gives explicit multiplication matrices. Take a linear form whose powers span the algebra, factor its characteristic polynomial over $\mathbb Q$, and recover $u,v$ as polynomials in that form. Such a form exists because the two univariate input polynomials have simple roots. The program checks the inverse coordinate identities. Linear inputs take a shorter direct path. These operations split the 14,391 boxes into 15,368 number-field factors. Direct substitution, general position, sorted capacities and real-root counts leave 390 factors with an eligible anchored point. They represent **660 real ordered parameter pairs** in the chosen chart. [Elimination](surface.py) · [Exact field and extension checks](finite.py)

At each surviving field, rebuild **all** eligible exterior points from all circle triples. Test every unordered pair, including its joining edge. Any real exterior point belongs to that same field under the given embedding, since three noncollinear old centers and three old radii determine its coordinates by a nonsingular linear system. An independent two-circle chord search, with the core order reversed, gives the identical pool at every field. Neither search finds a ten-point completion.

**Second elimination.** Change to orthogonal coordinates and set $s=u+5v,\ t=v$. Choose which of the five spokes outside $014$ can carry the one new length. Every other spoke must match an old value or that chosen spoke. This covers the all-old case as well. On each possible curve, project only onto $s$. For each irreducible bound $F(s)$, use polynomial gcds in $(\mathbb Q[s]/F)[t]$ to impose the alternative equalities together. A vertical curve uses a spoke constraint for its first bound in $t$. Remaining higher-degree roots are recovered by a number-field norm. Recheck the distances and incidences directly in the orthogonal frame.

This calculation gives 2,991 finite candidate visits after deduplication within each radii assignment. It yields the same 390 eligible fields. The replay compares the two complete sets of 528 field-and-radii assignments using a canonical polynomial representation of each ordered coordinate pair. Counting real embeddings gives 876 anchored ninth-point instances. Relabeling or renormalizing the same geometric configuration can produce different instances. [Independent elimination](sheared_surface.py) · [Set comparison](replay.py)

## Exact controls

At $(u,v)=(2,1/3)$, the surface core has exactly two eligible exterior points, $(-1/3,1)$ and $(7/3,-2/3)$. Each alone gives sorted multiplicities $1,1,2,2,3,6,6,7,8$. Their union remains in general position but has ten lengths, one occurring ten times.

The second control starts from Palásti's published eight-point crescent. Its raw coordinates give all multiplicities from one to seven and pass both incidence tests. On each of its eleven six-vertex subsets with six lengths, the chord search recovers the two actual omitted points together as a valid eight-point completion. [Control and reconstruction](chords.py) · [Palásti's figure in Burt et al.](https://arxiv.org/pdf/1509.07220#page=2)

## Reproduction and antecedents

From the parent directory, run the [release driver](../README.md) with `--stage eight-point-extensions`. It rebuilds both combinatorial enumerations before checking the finite cases, six flexible families, both elimination methods, exceptional parameters and geometric controls. [Extension verifier](replay.py) · [Release verification](../verification.md)

Erdős posed the multiplicity problem. Palásti constructed an eight-point example. Chen, Durst, Huynh, Miller, Palsson and Wang studied equality-pattern classification. Wang's nine-point work supplies the six-point tables, affine relations and the squared-distance reconstruction used in the earlier reduction. The result here uses that reduction and closes its six remaining flexible eight-point words. [Burt et al.](https://arxiv.org/abs/1509.07220) · [Chen et al.](https://arxiv.org/abs/1610.07836) · [Wang](https://arxiv.org/abs/2611.03688)

research for **Jacob Branch (@oakplank)**. **OpenAI Codex** derived the parameter charts and exclusions, wrote and ran the verifiers, and prepared this proof.
