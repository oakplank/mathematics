# Recovery from three radii or two perpendicular bisectors

Use the differences of two noncollinear core points from a third as a coordinate basis. The Gram matrix of the basis, which gives the inner product in these coordinates, follows from the three squared distances by polarization. Its entries lie in the field $K$ generated over the rationals by all squared core distances. Each anchor has coordinates in $K^2$ by subtraction of its squared-distance equations. These arguments also work over any real field containing the coordinates and Gram matrix of the anchors.

Let $m$ be the number of anchors and $k$ their number of distinct squared distances. A spoke is a segment from an additional point $x$ to an anchor. Call a spoke known if its squared length occurs among the anchors.

* Three known spokes determine $x$ over $K$. Subtracting their three circle equations in pairs gives two independent linear equations, since the centers are noncollinear.
* Two different equalities among the unknown spokes also determine $x$ over $K$. Each equality puts it on a perpendicular bisector. Distinct anchor pairs have distinct bisectors. For pairs sharing a vertex this follows from uniqueness of reflection. For disjoint pairs with a common bisector, either their midpoints coincide and all four endpoints are collinear, or there is a point on the bisector equidistant from all four endpoints. In the latter case subtract the squared distances along the bisector. Their difference is linear with nonzero slope because the midpoints differ. Both cases violate general position. The two distinct lines through $x$ therefore have a unique intersection.

Consequently any point outside $K^2$ has at most two known spokes and at most one equal pair among its unknown spokes. It must use at least $m-3$ distinct lengths absent from the core. If $k+m\ge13$, there are at most $9-k<m-3$ lengths available. Every added point then has coordinates in $K$. To construct the list, enumerate triples of anchor centers and known squared lengths, solve the two difference equations, and also enumerate intersections of pairs of bisectors. Finite testing suffices for each fixed realized core.

[Six-distance application](six-distance-cores/proof.md)
