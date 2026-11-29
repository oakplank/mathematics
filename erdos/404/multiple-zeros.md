# A factorial word with two double zeros away from −2

Research note, 28 November 2026. Jacob Branch directed the investigation. OpenAI Codex found the example and wrote the proof.

**Question.** Set $\pi_0(x)=1$ and $\pi_j(x)=\prod_{i=1}^j(x+i)$. A factorial word is a choice of digits $e_j\in\{0,1\}$ with $e_0=1$. For a prime $p$ it defines $F_e(x)=\sum e_j\pi_j(x)$ on the $p$-adic integers $\mathbb Z_p$. Durfee defines $K_p$ to be the set of zeros of all such words and asks whether a word has a multiple zero other than $-2$. A double zero has a Taylor expansion whose first nonzero term has degree two. [Durfee, §11.2, after Proposition 11.16](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/note.md?plain=1#L2049)

**Theorem.** For every prime $p\equiv1,4\pmod5$, the word supported at indices $0$ and $4$ has two distinct double zeros in $\mathbb Z_p$. Both are irrational over $\mathbb Q$. For all other primes this word has no zero in $\mathbb Z_p$.

**Proof.** Put $q(x)=x^2+5x+5$. Pair the outside and inside factors. Their products are $q(x)-1$ and $q(x)+1$. Hence
$$
 F_e(x)=1+(x+1)(x+2)(x+3)(x+4)=q(x)^2 .
$$
The discriminant of $q$ is $5$, so neither root is rational. For odd $p\ne5$, the quadratic has two simple roots modulo $p$ exactly when $5$ is a square modulo $p$. Quadratic reciprocity gives $(5/p)=(p/5)$, which is $1$ exactly for $p\equiv1,4\pmod5$. Each root lifts uniquely to $\mathbb Z_p$ by Hensel's lemma. At a lifted root $\alpha$, the linear coefficient in $q(\alpha+h)$ is $2\alpha+5$, whose square is $5$. Thus $F_e(\alpha+h)=5h^2+(4\alpha+10)h^3+h^4$, of order exactly two. For $p=2$, $q$ has no root modulo $2$. For $p=5$, a zero would give $(2\alpha+5)^2=5$, which has odd valuation and cannot be a square. This proves the theorem.

**Example.** At $p=11$, the two roots start at $1$ and $5$ modulo $11$. On positive integers, the polynomial identity reads
$$
 a!+(a+4)!=a!\,q(a)^2.
$$
In particular $1!+5!=121$. At $a=34$, $q(34)=1331=11^3$, so $34!+38!$ gains exactly six factors of $11$ over $34!$.

**Residue classes.** At each split prime and each integer $k\ge1$, precisely two residue classes modulo $p^k$ give a gain of at least $2k$ factors of $p$ for this *particular pair* of factorials. Indeed the gain is $2v_p(q(a))$, and each of the two simple roots modulo $p$ has one lift modulo $p^k$. For example, the classes modulo $121$ are $34$ and $82$. This gives finite witnesses on arithmetic progressions of density $2/p^k$. The starting integer can change with $k$. Whether one fixed positive start admits arbitrarily high valuation in Erdős #404 remains open. [Erdős problem 404](https://www.erdosproblems.com/404)

**Prior work and checks.** The square identity for four consecutive integers is classical. The Canadian Mathematical Society published it as an elementary exercise. The observation here is its application to the stated $p$-adic question. A check of Durfee's main note, his alternate note, the structure report, the public discussion and Kitamura's two repositories found no earlier application there. This is a scoped prior-art check. [Classical identity, Canadian Mathematical Society](https://cms.math.ca/wp-content/uploads/2024/01/Wholeissue_50_1_2.pdf) · [Durfee's structure report](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/data/round3/T1b-Kp-structure/writeup.md) · [Alternate note](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/note.md)

Lean verifies the factorial identity, both directions of the prime classification, the two distinct $p$-adic roots at every split prime, and the factorization excluding additional roots. It proves exact multiplicity two using Mathlib's polynomial root multiplicity and also computes the Taylor coefficient. It instantiates the result at $11$. The separate integer checker evaluated the original products and the first four lifting levels for every prime below $100$. The finite congruence count for general $k$ and irrationality are proved above. [Lean proof](QuarticWord.lean) · [Integer checks](check_roots.py)

To reproduce the checks from this directory after fetching the Mathlib cache with `lake exe cache get`, run

    lake env lean -DwarningAsError=true QuarticWord.lean
    python check_roots.py
