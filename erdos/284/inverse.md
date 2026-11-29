# The inverse of the shortest-length function

## The exact-length inverse

Write $a=e-1$. Let $g(n)$ be the smallest length of a list whose distinct denominators are at least $n$ and whose reciprocals sum to one. Let $f(k)$ be the largest possible value of the smallest denominator of an exactly-$k$-term list. For $k\ge3$ such lists exist, starting with $(2,3,6)$ and splitting the largest denominator. The harmonic bound $f(k)\le k$ makes the maximum finite.

For $n\ge2$ and $k\ge3$ one has $n\le f(k)$ if and only if $g(n)\le k$. Given a shorter list, replace its largest denominator $d$ by $d+1,d(d+1)$. The denominators stay distinct, the cutoff holds, and the sum stays unchanged. Repeat to reach $k$. In particular $g$ is nondecreasing and $f(k)=n$ exactly when $g(n)\le k<g(n+1)$. Equal adjacent values of $g$ give empty length intervals. [Lean proof of extension to exact length](Inverse.lean)

### Typical second-order size

Let $D_n=g(n)-an$ and $E_k=k-af(k)$. The source manuscript gives $-O(1)\le D_n\le C\log n$ for all $n\ge2$, and, for each $\varepsilon>0$, a $c_\varepsilon>0$ with $O_\varepsilon(x^{1/2+\varepsilon})$ starts satisfying $D_n\le c_\varepsilon\log n$ through $x$.

The inverse first satisfies $-O(1)\le E_k\le C'\log k$ for all $k\ge3$. The lower bound uses $g(f(k))\le k$. For the upper bound, choose $n=\lfloor(k-B\log k)/a\rfloor$ with $B>C$; the upper bound on $g(n)$ gives $g(n)\le k$ for all large $k$.

For a length with $E_k\le b\log k$, put $n=\lceil(k-b\log k)/a\rceil$. Then $f(k)\ge n$ and $D_n\le b\log k\le2b\log n$ for large $k$. The function of $k$ inside the ceiling has derivative $(1-b/k)/a\ge1/(2a)$ for all large $k$. Each integer cutoff has at most $1+\lceil2a\rceil$ preimages. Choose $2b\le c_\varepsilon$. Thus the number of such lengths is $O_\varepsilon(x^{1/2+\varepsilon})$ through $x$. In particular $k/a-f(k)$ has order $\log k$ for almost every $k$.

### Denominators in near-maximizing lists

Fix $B\ge0$, $0<\alpha<1$, and $\varepsilon>0$. Outside $O_{B,\alpha,\varepsilon}(x^{\max(1/2,\alpha)+\varepsilon})$ lengths $k\le x$, every exact-$k$ list whose smallest denominator is at least $f(k)-B\log k$ has order $\log k$ denominators greater than $\exp(k^\alpha)$.

Choose a large constant $A$ so every list in the statement has minimum at least $n_k=\lfloor k/a-A\log k\rfloor$. This uses the all-length estimate for $f(k)$. Its length satisfies $k-an_k=O_A(\log n_k)$ and the map $k\mapsto n_k$ again has bounded fibers. Choose $\alpha'>\alpha$ with $\alpha'<1$ and $\alpha'-\alpha<\varepsilon/2$. For large $k$, $n_k^{\alpha'}\ge k^\alpha$. Section 6 of the source with $\alpha'$ and error exponent $\varepsilon/2$ gives the lower count. For the upper count, apply its harmonic loss inequality at $n_k$, since $\exp(k^\alpha)>20n_k$ for large $k$. [Source manuscript](../295/typical-excess.md)

### Exact relation between the two distributions

Let $\psi:\mathbb R\to\mathbb R$ be bounded and measurable. For integers $2\le m<M$ there is the exact identity
$$
\int_{g(m)}^{g(M)}\psi(t-af(\lfloor t\rfloor))\,dt
=\sum_{n=m+1}^{M}\int_{D_n}^{D_n+a}\psi(y)\,dy
+\int_{D_m}^{D_M}\psi(y)\,dy .
$$
The last integral is oriented. On $[g(n),g(n+1))$ the left integrand is $\psi(t-an)$. The substitution $y=t-an$ gives the interval $[D_n,D_{n+1}+a)$. Splitting off $[D_{n+1},D_{n+1}+a)$ leaves integrals from $D_n$ to $D_{n+1}$ that telescope.

For example, take $m=X$, $M=2X$, $L=\log X$, and $\psi(y)=\varphi(y/L)$ for a bounded 1-Lipschitz function $\varphi$. On the left replacing $t$ by its integer part costs at most $1/L$ per unit interval. On the right, replacing each integral by $a\varphi(D_n/L)$ costs at most $a^2/(2L)$. The last term is $O(\|\varphi\|_\infty\log X)$ by the all-start bounds. Dividing by the respective lengths $g(2X)-g(X)=aX+O(\log X)$ and $X$, the two empirical averages therefore differ by $O_\varphi(1/\log X)$. This transfers any future limiting distribution on that scale, including along subsequences. This identity is a general property of monotone integer staircases. Its application here uses the exact-length inverse. [Lean proof of the telescoping algebra](Inverse.lean)
