# Seven points in a ten-point crescent must determine at least seven distances

**Theorem (computer-assisted).** No seven-point set that determines exactly six distances extends to a ten-point planar crescent. The three added points may lie anywhere in the real plane. Together with the earlier exclusion of at most five distances, this proves that every seven points in a ten-point crescent determine at least seven distances. [Earlier theorem](../five-distance-cores/proof.md)

A planar crescent has no three points on a line and no four points on a circle. In a ten-point crescent the nine distinct distances occur on $1,2,\ldots,9$ unordered pairs, in some order. All calculations below use squared distances. Squaring preserves equality and multiplicity.

**Consequence.** Choose one endpoint from each of the three edges carrying the distances of multiplicities one and two. Delete the chosen vertices and keep any seven survivors. Those seven must see **each of the seven distances of multiplicities three through nine**. More generally, for any three distance values, at least four vertices are needed to meet all edges of those values. Otherwise deleting three vertices would leave seven points with at most six distances. The existence of a ten-point crescent with the remaining seven-distance core is open in this work.

There are **154 isolated similarity classes and eleven one-parameter families** of general-position seven-point sets with exactly six distances. Here a similarity may include a reflection. The extension test covers every class and every admissible real parameter. This is Jacob Branch directed this investigation. OpenAI Codex derived the seven-point reduction and wrote the new verifiers. The proof uses Yifei Wang's six-point results through Vishaal Surya's pinned reproduction. Independent human review is pending. [Wang, §§3–4](https://arxiv.org/html/2611.03688v1#S3) · [Surya's reproduction and provenance](https://github.com/Vishaal-Surya/erdos-217-n9-verification/tree/78fb7870802c6da5f182b194dbba3dbeab2bcc8e)

## 1. Which six-point patterns can occur together?

A distance pattern gives the same label to edges with equal length. Each six-point subset of the proposed seven points has at most six labels. Wang's Proposition 3.4 and the exclusions of §4 apply to all such subsets in general position. The generation uses arbitrary class sizes. Wang's surviving six-point tables contain 4,450 patterns with finitely many normalized distance tuples and 187 remaining patterns. Call these tables $F$ and $U$. We include their four- and five-label entries. [Wang, Proposition 3.4 and §4](https://arxiv.org/html/2611.03688v1#S3) · [Pinned tables](https://github.com/Vishaal-Surya/erdos-217-n9-verification/tree/78fb7870802c6da5f182b194dbba3dbeab2bcc8e/data)

First ask whether some six-point deletion must belong to $F$. If one does, its seven-point extension has finitely many shapes. Such a deletion has five or six distances. At most one new distance can occur on the six edges from the seventh point. If at most two of these edges had old lengths, at least four neighbors would lie on the same circle. Thus three old lengths suffice to locate the seventh point by subtracting circle equations.

To find the exceptions, join two six-point patterns on five ordered vertices. Their equality words on the ten shared edges must agree after relabeling. Inject the additional labels of the second pattern into all admissible names, try each possible label on the edge between the two new vertices, and test the other five deletions. Permuting vertices and renaming labels identifies equivalent patterns. Using $U$ alone gives eleven six-distance patterns. Using $F\cup U$ and applying the elementary general-position tests gives **312**. A separate enumeration starts from each six-point representative, tries every assignment to the six edges of a new vertex and checks all deletions. Its 312 keys agree exactly. Both routes also give the same eleven $U$-only patterns. [Indexed join and direct enumeration](stars.cpp) · [Separate Python residual join](overlap.py) · [Eleven residual keys](residual.txt)

## 2. The isolated shapes

Let $z_0,\ldots,z_5$ be the distinct positive squared lengths, with $z_0=1$ by scaling. Write $D_{ii}=0$ and $D_{ij}=z_{c_{ij}}$ for the label $c_{ij}$ on edge $ij$. The matrix with entries $D_{0i}+D_{0j}-D_{ij}$, for $i,j>0$, has rank at most two. It is twice the Gram matrix of the six vectors from point 0. Its three-by-three minors give homogeneous cubic equations. Parallelograms and equilateral triangles with their centers give linear squared-length equations. Multiply these by each quadratic monomial. When a cubic relation is divisible by a positive length or a difference of distinct lengths, cancel that factor and include the cubic consequences. Repeat until the relation space stops growing. Each operation holds for every permitted realization. [Exact cubic reduction](../five-distance-cores/relations.py) · [Geometric identities](https://arxiv.org/html/2611.03688v1#S2)

The vector of 56 cubic monomial values lies in the nullspace of these equations. The 312 patterns give the following dimensions.

| Nullspace dimension | 0 | 1 | 2 | 3 | 4 | 7 |
|---|---:|---:|---:|---:|---:|---:|
| Patterns | 163 | 12 | 114 | 8 | 4 | 11 |

Dimension zero excludes a pattern since $z_0^3=1$. The eleven dimension-seven patterns are exactly the eleven from $U$ alone.

For each of the other 138 patterns, row-reduce a row basis of the nullspace. Its pivot monomials form a list $b$, starting with $1$ after normalization. Each pivot has a factor $z_0$. Thus $z_i b_j$ is represented by a cubic column, replacing one $z_0$ by $z_i$. The reduced rows express it as a rational linear combination of $b$. For a linear form $t=\sum c_i z_i$, this gives a rational matrix $M$ with $t b=M b$ at each realization, writing $b$ as a column. Its characteristic polynomial vanishes at each possible $t$. The verifier finds a form for which the coefficient rows of $1,t,\ldots,t^{d-1}$ are independent, where $d$ is the nullspace dimension. Inverting these rows expresses each label as a polynomial in $t$. The largest matrix has order four.

Factor the characteristic polynomial over the rationals. For each irreducible factor $f$, use the field $\mathbb Q[t]/(f)$. Its different real roots give different real embeddings. Reconstruct the points in the basis from point 0 to points 1 and 2. Set $a=D_{01}=1,\ c=D_{02},\ b=(a+c-D_{12})/2$, and let

$$
 H=\begin{pmatrix}a&b\\b&c\end{pmatrix}.
$$

Require $\det H>0$. At each vertex $i$, invert $2H$ on the column $(a+D_{0i}-D_{1i},\,c+D_{0i}-D_{2i})$. Check all 21 squared distances, distinct labels, all triangle areas and all four-point circle determinants. The latter use the rows $(1,x,y,(x,y)H(x,y)^{\mathsf T})$. Rational Sturm sign counts give the exact number of real roots with positive determinant. These conditions suffice since the coordinates realize every prescribed edge in a positive definite metric.

There are 98 realizable isolated patterns, one irreducible factor for each, and 161 normalized real tuples. To count shapes, let the vertex permutations preserving each equality pattern act on its labels. If an induced label permutation fixes a tuple up to positive scaling, comparison of the largest length gives scale one. Distinct lengths then force it to fix every label. The group of induced label permutations therefore acts freely on normalized tuples. Dividing the tuple count in each pattern by its group size gives **154 similarity classes**. Labeled distances fix a noncollinear configuration up to rigid motion. [Reconstruction, Sturm counts and symmetry check](rigid.py) · [138 univariate certificates, coefficients in ascending order](isolated.jsonl)

## 3. The eleven flexible families

Choose the least equality word over all vertex orders. The first three points form an equilateral triangle with squared side one. Convert each decimal key in the residual list to base eight. Read one digit per edge, first by increasing larger vertex index and then by increasing smaller index. Digits 1 through 6 denote the labels in the order below. The equations for $u,v$ use the polynomials

$$
\begin{aligned}
 A&=(u-v)^2-2u-v+1,\\
 B&=u^2-uv-2u+v^2-2v+1,\\
 C&=u^2-uv-\tfrac43u+v^2-\tfrac43v+\tfrac79,\\
 D&=u^2+uv-4u+v^2-4v+\tfrac{13}3.
\end{aligned}
$$

| Row | Six normalized squared lengths | Equation |
|---:|---|---|
| 1 | $1,3,u,v,v+1,-u+2v+2$ | $A=0$ |
| 2 | $1,u,v,u+v,1/3,(u+v)/3$ | $B=0$ |
| 3 | $1,u,v,u+v,2u+2v-1,2v+1$ | $B=0$ |
| 4 | $1,u,v,u+v,2u+2v-1,3v$ | $B=0$ |
| 5 | $1,u,v,u+v,2u+1,2u+2v-1$ | $B=0$ |
| 6 | $1,u,v,u+v,2u+1,2v+1$ | $B=0$ |
| 7 | $1,u,v,u+v,2u+1,2u-v+2$ | $B=0$ |
| 8 | $1,u,v,u+v,2u+2v-1,2u+1$ | $B=0$ |
| 9 | $1,1/3,u,v,(u+v)/3-2/9,u+v-2/3$ | $C=0$ |
| 10 | $1,1/3,u,v,4-u-v,3$ | $D=0$ |
| 11 | $1,u,v,v+1,-u+2v+2,u+2v$ | $A=0$ |

The row reduction expresses the labels in terms of the two pivot variables $u,v$. Higher pivot monomials are products of the labels. Substitute and require that every monomial column equal the product of its three labels. Also impose all 21 distance equations from the anchor reconstruction. In each row one resulting equality is a nonzero constant times the displayed conic and every other equality is divisible by it. This excludes any isolated solutions off the conic. [Equations](../five-distance-cores/cores.py) · [Verified parameterizations and coordinates](curves.py)

The following rational parameters cover every admissible real point on each conic.

- For $A=0$, take $t=u-v$. Then $u=(t^2+t+1)/3$ and $v=(t-1)^2/3$.
- For $B=0$, take $t=(v-1)/u$. Then $u=3/(t^2-t+1)$ and $v=1+tu$. The squared length $u$ is positive.
- For $C=0,D=0$, take $t=(v-4/3)/(u-1/3)$. Put $e=-1,+1$, respectively, and $s=(2+et)/(t^2+et+1)$. Then $u=1/3+s$, $v=4/3+ts$. The omitted line $u=1/3$ merges two labels.

Use axes that meet at 60 degrees, so the squared norm is $Q(x,y)=x^2+xy+y^2$. Reconstruct the seven points from their distances to the first three. Clear a common denominator by scaling all coordinates. This gives polynomial coordinates $P_i(t)$ and polynomial squared lengths. The verifier checks all 21 polynomial identities. It excludes zeros of the core incidence determinants and of the length values and their pairwise differences. Each family has general-position members at both $29/13$ and $-19/8$. For a concrete example, row 2 at $t=3$ gives

$$
 (0,0),(21,0),(0,21),(24,-15),(-15,12),(12,24),(7,7).
$$

Its six squared lengths are $147,189,399,441,1008,1197$.

## 4. Test three arbitrary additional points

Call a segment from an added point $x$ to a core point a *spoke*. There are seven spokes and at most three lengths absent from the core. If three spokes have core lengths, subtract their circle equations in pairs. The two linear equations are independent because the three centers are noncollinear. Otherwise at least five spokes use the three new lengths. They include two distinct equal pairs. Intersect the two perpendicular bisectors. Distinct core segments have distinct perpendicular bisectors in general position. For disjoint segments with a common bisector, either all endpoints lie on one line or some point of the bisector is equidistant from all four endpoints. Segments sharing an endpoint cannot have the same bisector. Thus two such bisectors passing through $x$ meet in one point. This recovery result comes from the earlier six-anchor work. [Full bisector and reconstruction argument](../recovering-from-a-core.md)

Try all three-center choices with assigned core lengths, and all pairs of bisectors. A three-center candidate must satisfy the original circle equation. Sort the edge counts of a partial set as $c_1\ge\dots\ge c_k$. It can be part of a ten-point crescent only if $k\le9$ and $c_j\le10-j$ for every $j$. At ten distinct points, 45 edges exactly fill the capacities, so these bounds then suffice for the multiplicities. Include the three distances between the added points and check full general position.

**Isolated cores.** All constructions use field operations. One calculation per irreducible factor tests all its real embeddings, with no coordinate bound. Across the 98 factors, we counted 796 qualified individual positions and 211 multiplicity-compatible pairs. No triple completed a crescent. [Fixed-core verifier](rigid.py)

**Flexible cores.** Work over the rational functions in $t$. Each linear construction gives coordinates $(X(t)/W(t),Y(t)/W(t))$. At an admissible parameter where two distinct bisectors meet, their original determinant is nonzero. Three-center determinants likewise never vanish in a valid core. Thus a specialized construction that produces a required point occurs in the symbolic list with a nonzero denominator there.

Call a formula *generic* when it passes its equalities, multiplicity bounds and non-incidence tests outside finitely many parameter values. For a formula that needs an original circle equation, if none of its alternative circle equations holds identically, factor all the nonzero residuals. It can qualify only at their roots. Otherwise consider the distinct polynomial edge values after clearing one common squared denominator. If there are ten or more, pick any ten. At least two of those ten must agree at a valid parameter. Factor their pairwise differences. If there are at most nine but the counts fail, any change in counts again requires a merger, so use all differences among the distinct values. An identically zero non-incidence determinant rules out the formula at every defined parameter. At each irreducible factor $f$ of interest, test in $\mathbb Q[t]/(f)$, discarding zero denominators, coincidences and degeneracies. This simultaneously covers every real conjugate and may harmlessly include nonreal roots.

This gives the generic individuals and all factors supporting additional positions. Check the 36 edges for every pair of generic individuals. If a pair fails generically, the same difference test finds any factors where it can pass. Then check each triple whose pairs all passed generically. If the triple has at most nine generic distances and the full multiplicities fail, specialization cannot give nine distances with the correct counts. If it has more, a merger among any ten is necessary. A successful triple containing a nongeneric individual or pair is already covered by a recorded factor. At **every** recorded factor, evaluate the possible individuals, discard duplicates, and test all triples from that pool.

| Family | Generic individuals | Factors retained at individual stage | Generic compatible pairs | All factors tested | Individuals over factors | Compatible pairs over factors |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 5 | 36 | 0 | 38 | 246 | 60 |
| 2 | 0 | 30 | 0 | 30 | 99 | 3 |
| 3 | 9 | 98 | 0 | 99 | 1,023 | 450 |
| 4 | 8 | 56 | 0 | 58 | 519 | 91 |
| 5 | 14 | 74 | 6 | 85 | 1,249 | 683 |
| 6 | 15 | 48 | 0 | 61 | 928 | 179 |
| 7 | 11 | 89 | 1 | 89 | 1,093 | 194 |
| 8 | 11 | 73 | 5 | 73 | 885 | 459 |
| 9 | 9 | 56 | 0 | 56 | 630 | 12 |
| 10 | 9 | 18 | 0 | 18 | 162 | 54 |
| 11 | 11 | 71 | 0 | 77 | 928 | 311 |

The individual counts include the single-point geometry and multiplicity tests. The last column counts pairs passing the multiplicity test and can include degenerate pairs. There were zero generic ten-point completions and zero completions over all 684 family–factor cases. This proves the theorem. [Symbolic and specialized tests](curves.py)

## 5. Verification and replay

For each isolated core, a second calculation starts with **two** old circles. Write their radical line, the line on which their squared-distance equations agree, as $p+\alpha v+s w$. Here $v$ joins the centers, $w$ is perpendicular to $v$, and $\alpha$ is fixed by the two radii. The circle equation fixes $s^2$. Using this equation, each squared spoke length becomes an affine function of $s$. The two chosen spokes are constant. Each of the other five has nonzero slope since no core triple is collinear. At most one pair of these functions can agree identically, because such an equality identifies a perpendicular bisector with the radical line. Together with the six old constants, there are at least ten distinct affine functions. Two among any ten must agree at a solution. Solve each such linear equation and check the circle equation. With at most one old spoke, use two equal-spoke bisectors. This second search reproduced the complete individual pools and pair counts for every isolated core. It also checked all triples of its qualified individuals. [Independent two-circle verifier](checks.py)

For each of the 684 family–factor cases, a fresh search in the specialized field started from the seven anchors in reverse order. It reproduced the individual pool and multiplicity-compatible pair count. A separate real-algebraic circle search at each of the two held-out parameters in each family tried both square roots of circle intersections. All 22 searches returned the same individual pools as the symbolic calculation. They take the seven core coordinates as input. [Specialization controls](checks.py) · [Real circle intersections](../five-distance-cores/extend.py)

As a positive control, start from each of the 31 five-point subsets of Palásti's eight-point crescent that has six or seven lengths. With capacities one through seven, the three-point search recovered the actual omitted triple all 31 times. Two seven-point deletions of the same example have exactly six distances. For one of these the search retained 20 possible eighth points and 17 multiplicity-compatible pairs. It recovered the known eighth point and found zero ten-point completions. [Palásti example in Burt et al., Figure 1](https://arxiv.org/pdf/1509.07220#page=2) · [Coordinates and controls](checks.py)

From this folder, the tested Windows command is <code>py -3.13 -B -u replay.py</code>. The run used Python 3.13.2, GNU C++ with C++14 support and <code>python-flint==0.9.0</code>. The program uses the neighboring seven-core verifier. It reads locally cached public tables if present, otherwise it downloads the two pinned files and checks their SHA-256 digests. The replay recomputes the new seven-point results and compares them with the saved finite certificates. Its starting input is the previously certified six-point cover. The complete run took 226.7 seconds. [Replay](replay.py) · [Verification log](../verification.md) · [Run record](../verification.md)
