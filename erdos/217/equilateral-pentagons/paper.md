# Three missed vertices is the sharp limit for an equilateral pentagon

Jacob Branch (@oakplank) · Research preprint · 30 November 2026

**Theorem.** Let $P=(A,B,C,D,E)$ be five distinct points in the Euclidean plane. The five cycle edges have one length. The five diagonals have different lengths, each different from the side. No three points of $P$ are collinear and no four are concyclic. The cycle may cross itself. Let $L$ be its set of six lengths.

Count a vertex $p\in P$ if there is a point $x\notin P$ such that $P\cup\{x\}$ is in general position, $|x-p|\notin L$, and $|x-q|\in L$ for all four other $q\in P$. **At most three different vertices can be counted.** The bound is attained with all the witnesses in general position together.

**Consequence.** No planar ten-point crescent contains such a cycle with its six lengths of multiplicities 4 through 9. This consequence uses the rare-edge theorem proved in the companion package. The three-vertex theorem itself uses only the six-point conditions in its statement. The construction below also gives 18 matching cross segments outside the previously tested 60-degree family. The maximum number of unlabelled matches over all pentagons remains open here. [Rare-graph theorem](../rare-distances/README.md)

## Why a crescent would need four

Erdős asks for planar sets in general position whose unordered-pair distance multiplicities are $1,2,\ldots,n-1$. General position means no three collinear and no four concyclic. At ten points the distances of multiplicities 1, 2 and 3 account for six rare pairs. Every pair in the proposed pentagon is ordinary, meaning its length has multiplicity at least 4. Its five vertices therefore form an independent set in the graph of rare pairs. [Erdős's paper, p. 167](https://www.renyi.hu/~p_erdos/1987-27.pdf) · [Problem 217](https://www.erdosproblems.com/217)

The ten-point reduction permits two rare graphs. A path on four vertices together with three disjoint edges has 24 independent five-sets. Each contains an endpoint of each disjoint edge and an independent pair of path vertices. The three disjoint edges give three different missed vertices. At least one remaining path vertex has exactly one neighbor in the chosen path pair. This gives a fourth miss. In the other graph, the independent set consists of the isolated vertex, one triangle vertex and one endpoint of each of three disjoint edges. A remaining triangle vertex and the three opposite endpoints give four different misses. [Upstream proof and hypotheses](../rare-distances/README.md) · [Direct enumeration](checks/graphs.py)

| Rare graph | Matching spokes at the five outside points | Distinct vertices each missed by a four-spoke point | Independent five-sets |
|---|---|---:|---:|
| Path and three edges | 3, 4, 4, 4, 4 | 4 | 16 |
| Path and three edges | 4, 4, 4, 4, 4 | 5 | 8 |
| Triangle, three edges and an isolated vertex | 4, 4, 4, 4, 4 | 4 | 24 |

## All shapes in two parameters

Normalize $A=(0,0)$, $B=(1,0)$. Put

$$
 C=\frac{(2,2a)}{1+a^2},\qquad
 E=\frac{(1-b^2,2b)}{1+b^2},\qquad
 H=(1+a^2)(1+b^2),\quad J=H+8b(b-a).
$$

These circle parameters omit only $C=A$ or $E=(-1,0)$, both forbidden. Write $T(x,y)=(-y,x)$. Since $|E-C|^2=J/H$, the two closing vertices are

$$
 D=\tfrac12(C+E)+\frac{U}{2J}T(E-C),\qquad U^2=R=J(4H-J).
$$

A strict real core has $a b\ne0$ and $0<J<4H$. At $J=0$ the two centers coincide. At $J=4H$ the three points $C,D,E$ lie on a line. Also $a^2=3$ forces $AC=1$, and $3b^2=1$ forces $BE=1$. Reflection in $AB$ lets each search take one sign of $a$. Both signs of $U$ are retained. The inherited chart clears denominators by the common scale $2HJ$. [Chart and edge identities](geometry/pentagon_curves.py)

## Four specified radii

Fix one missed vertex and assign a squared radius from the six squared core lengths to each of the other four centers. Give the missed spoke a seventh, distinct label. The local tests exclude four neighbors on one circle, three points on one perpendicular bisector, three intersections of two distinct-center circles, and a quadrilateral whose three pairs of opposite edges have equal lengths. There are 1,223 allowed words out of $6^4=1,296$ at each missed vertex. A separate enumeration checks all 6,480 local decisions. [Wang, Lemmas 2.3 and 2.4](https://arxiv.org/html/2611.03688v1#S2) · [Local checks](checks/controls.py)

Three specified radii to noncollinear centers determine at most one point. Subtract the circle equations to find its coordinates. Test its distances to the first and fourth centers. A second derivation uses the Gram determinant of a triangle and the affine dependence of the four centers. After clearing nonzero denominators, each derivation gives two equations

$$
 u+vU=0,\qquad w+hU=0.
$$

Thus $u^2-Rv^2,\ w^2-Rh^2,\ uh-vw$ all vanish. Before taking their common polynomial factor, the calculation divides out powers only of $1+a^2,1+b^2,a,b,J,4H-J$. These factors cannot vanish at a strict real core. The program checks that the equation list for every allowed word contains a nonzero polynomial. [Exact equations](geometry/right_angle_exceptions.py) · [Elimination](checks/project.py)

### Isolated points and sheet changes

Let $G$ be the GCD of the nonzero equations after those divisions. A solution off $G=0$ must satisfy the equations divided by $G$. Their common zeros form a finite set. Eliminate $b$ to bound the possible values of $a$, and eliminate $a$ to bound $b$. Each nonzero pairwise resultant gives a necessary condition. If both equations have degree zero in the eliminated variable, use their coefficient GCD. A linear combination supplies a nonzero resultant if needed. Factor the GCD of the resulting necessary conditions over the rationals. The Cartesian product of the two real root lists includes every finite solution. Extra pairs are tested against the original geometry.

Now take an irreducible factor $F$ of $G$. If both coefficients $v,h$ vanish identically modulo $F$, the norm equations imply the same for $u,w$. Both residuals then vanish on the full lifted curve $F=0,\ U^2=R$. Every point of that set lies on a curve component. Two equations in three variables leave every component at least one-dimensional, and projection to $F=0$ has finite fibers.

Otherwise choose a coefficient nonzero modulo $F$, say $v$. Wherever $v\ne0$, the required sheet is $U=-u/v$. The norm and determinant identities modulo $F$ give the closing equation and the second residual on that sheet. **Every point with $F=v=0$ is included in a separate finite search**, even when the other sheet is generically impossible. Interchange the residuals if $h$ is used. The two length-collision factors $a^2-3$ and $3b^2-1$ are discarded by their direct geometric contradictions. [Branch calculation](checks/curves.py)

Rotate any potentially exceptional missed vertex to $D$. Its isolated part and its sheet-change part are covered by the two finite searches above. Suppose instead that all four required witnesses belong to the remaining parts. Each then lies on a curve of actual four-radius solutions. General position, distinct lengths and a missed fifth spoke are open conditions on its component. If they hold at the given point, no quantity required to be nonzero can vanish identically on that component.

Return to one fixed labeling. A cyclic relabeling followed by normalization along a unit edge is an invertible rational coordinate change on the strict shape space. The new half-angle denominators are nonzero there. A nonconstant lifted curve projects to a nonconstant parameter curve because each parameter pair has at most two closing vertices. Its projected equation therefore divides the GCD for that word in the fixed chart. Even the original special point belongs to a projected factor whose generic sheet admits the corresponding witness. This transfers the actual lifted components and accounts for the isolated points where a projected equation could switch sheets.

### Intersections of moving families

For each missed vertex, test every GCD factor over the fraction field of $\mathbb Q[a,b]/(F)$. A value $s+tU$ is zero if both coefficients vanish or if the sheet is $U=-s/t$ and its square is $R$. When the square root splits, test both signs. Reconstruct each candidate and test the core lengths, its four radii, and general position of its six points. A generically successful fifth spoke may be kept for this upper bound. Each missed vertex has just four projected factors that pass. Across the pentagon there are 17 different factors. Fourteen carry one possible miss each and three carry two. Both formulations give the same factors and roles. [All factor coefficients and roles, in the first array](curves.json) · [Second calculation](audit-curves.json)

Four roles must therefore use at least two distinct factors. Rotate one required role to a fixed place and intersect each of its four factors with the other factors. Check that all distinct factors are coprime. The 58 relevant pairings give finite root covers in both coordinates. At every pair of real roots, evaluate all 17 factors with certified enclosures. Retain any role whose factor might vanish. The first search, requiring $D$, has no pair with four possible roles. The audit requires $A$ and uses the opposite sign of $a$. It retains four parameter pairs. Their eight closing vertices all fail the four-role test by the spoke equations. [Complete intersection test](checks/crossings.py)

## Verifying the finite cases

The program encloses the roots of each integer polynomial with FLINT. It checks that every nonreal enclosure has imaginary interval disjoint from zero and that the real enclosures are pairwise disjoint. Separated intervals prove inequality. Overlapping intervals keep a candidate for further tests. [FLINT root enclosures](https://flintlib.org/doc/arb_fmpz_poly/index.html)

The first search finds possible witnesses by intersecting pairs of circles on unit-edge bases $AB$ and $CD$. Every four-center set contains at least one of those bases. It also reconstructs candidates by subtracting three circle equations. The audit uses a different triple and its Gram matrix to enumerate radii and reconstruct points. The primary check uses triangle areas and a circle determinant. The audit verifies forbidden incidences with the squared-distance triangle and Ptolemy identities. A point with a fifth matching spoke cannot witness a genuine miss. [Circle enumeration](checks/points.py) · [Gram enumeration](checks/gram.py) · [Exact geometric checks](checks/certify.py)

For an equality left unresolved by intervals, specify $a,b$ by irreducible integer polynomials and their real-root indices. When one is a polynomial in the other, reduce in that number field. The program may propose the polynomial using lattice reduction. It proves the identity modulo the defining polynomial and separates its real value from every other root before using it. A fallback works in $K=\mathbb Q(a)$. To test $h(a,b)=0$, compute the GCD of $h(a,Y)$ and the minimal polynomial of $b$ in $K[Y]$. The GCD and its complementary factor are coprime. Isolate the specified root to decide which vanishes. Test $s+tU$ by its norm and the signs of its coefficients on the specified real sheet. [Number-field verification](checks/numberfield.py) · [Two-root and radical tests](checks/exact.py)

| Calculation | First formulation | Fresh audit |
|---|---:|---:|
| Locally possible words at the canonical missed vertex | 1,223 | 1,223 |
| Isolated root-box visits before testing the two sheets | 107,180 | 73,126 |
| Isolated records passed to exact geometry | 716 | 721 |
| Sheet-change records passed to exact geometry | 40 | 52 |
| Different root boxes at intersections of moving curves | 904 | 832 |
| Boxes there with four possible curve roles | 0 | 4 |
| Records retaining four individually possible misses after all tests | **0** | **0** |

These are visits or bounding records, as marked. The two systems produce different extra roots. Neither search needed a restriction on distances or incidences between witnesses. This proves the three-vertex theorem.

## A ten-point example attaining three

![Three exact witnesses. Solid blue segments match one of the six pentagon lengths. The dashed red segment has a different length.](example.svg)

Use the chart above. Let $a$ be the unique root in $(0,1)$ of

$$
 a^6-4a^5+3a^4+8a^3+19a^2-116a+81=0.
$$

Set $b=(1584-401a-156a^2-10a^3+52a^4-17a^5)/360$ and take the positive closing root $U$. Each row determines an outside point by any three of its named radii. A dash marks a length outside $L$.

| Point | To $A$ | To $B$ | To $C$ | To $D$ | To $E$ |
|---|---|---|---|---|---|
| 1 | $AD$ | side | $BE$ | $AC$ | — |
| 2 | $BD$ | $AC$ | $BD$ | — | side |
| 3 | — | $AC$ | $CE$ | $BD$ | $AD$ |
| 4 | $BE$ | $BD$ | — | $AC$ | — |
| 5 | side | $AD$ | — | — | $AC$ |

The first three points miss $E,D,A$. Exact arithmetic verifies all 25 entries, 120 nonzero triple determinants and 210 nonzero circle determinants. No two directed cycle edges make a 60- or 120-degree angle. There are 18 matching cross segments. Across all 45 pairs there are 18 lengths. Their multiplicities are eleven 1s together with 2, 3, 3, 5, 5, 6 and 10. A standalone Python check gives all ten Cartesian coordinates as integer polynomials in $a$, with the side scaled to 480. It proves irreducibility modulo 7 and checks the full configuration by integer polynomial arithmetic. [Exact construction](checks/sharp.py) · [Standalone coordinates and check](checks/witness.py)

## Reproduction and review

Run from the `checks` folder. The driver rebuilds both projections, all generic and exceptional curves, every intersection, and all exact checks. It hashes the four upstream source files. It also rechecks the earlier cubic 18-match control, a forced coincidence, an impossible four-radius word, a purely vertical specialization and a switch to the other quadratic sheet.

~~~powershell
uv run --no-project --isolated --with python-flint==0.9.0 --with sympy==1.14.0 python -B -u replay.py
~~~

The two computations share the pentagon chart, FLINT and the local admissibility conditions. They use separate circle and Gram equations, opposite reflection choices, and different fixed roles for the moving-curve intersections. Independent human review and a historical priority review remain open. [Replay driver](checks/replay.py) · [Full output](verification.txt)

## Acknowledgments

Paul Erdős posed the planar multiplicity problem. Yifei Wang proved the nine-point obstruction and supplied the local tests used here. [Wang's paper](https://arxiv.org/abs/2611.03688)

Jacob Branch (@oakplank) directed this research. OpenAI Codex (GPT-6.2 Astra) derived the three-miss obstruction and its sharp example, wrote the two computations and prepared this note.
