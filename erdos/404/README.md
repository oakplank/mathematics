# No isolated points in the factorial-sum set $K_p$

**Jacob Branch (@oakplank)** · 27 November 2026

Jacob Branch directed the investigation. OpenAI Codex developed the multiplicity argument, wrote the Lean proof and drafted this note. Lean verified the multiplicity bound and the example showing it is sharp at $p=2$.

**Theorem.** For every prime $p$, every point of $K_p$ is a limit of distinct simple zeros of factorial series. In particular, $K_p$ is perfect. This answers the question Nathan Durfee asks immediately after Proposition 11.16 in his October 2026 note on Erdős problem 404. [Durfee, §11.2, fixed revision](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/note.md?plain=1#L1994-L2049)

## Multiple zeros away from −2

The word supported at indices 0 and 4 answers the other question after Durfee’s Proposition 11.16. Its two double zeros exist exactly at primes congruent to 1 or 4 modulo 5. [One-page proof](multiple-zeros.pdf) · [Proof and credits](multiple-zeros.md) · [Lean verification](QuarticWord.lean) · [Related three-zero bound at 2](two-adic-zero-count.md)

## What the theorem says

Two $p$-adic integers are close when they agree modulo a large power of $p$. Write $\pi_0(x)=1$ and $\pi_j(x)=(x+1)\cdots(x+j)$. For an ordinary positive integer $a$, these products give $(a+j)!/a!$. Thus the functions below extend the normalized sums of distinct factorials in the original problem. [Erdős problem 404](https://www.erdosproblems.com/404)

Choose digits $e_j\in\{0,1\}$ with $e_0=1$, and put $F_e(x)=\sum_{j\ge0}e_j\pi_j(x)$. This series converges on the $p$-adic integers $\mathbb Z_p$. The set $K_p$ consists of all $x\in\mathbb Z_p$ for which some choice of the digits gives $F_e(x)=0$. A *simple zero* has nonzero first derivative. A set is *perfect* if it is closed and has no isolated points. [Durfee, Proposition 1.2 and Theorem 11.11](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/note.md)

Concretely, fix any $x\in K_p$ and any positive integer $r$. There is a different point $x'\in K_p$ with $x'\equiv x\pmod{p^r}$. The digit choices for $x$ and $x'$ may differ.

## Proof

**1. Testing multiplicity at a nearby integer.** Let $x$ be a zero of $F_e$ with multiplicity $k$. This means the first nonzero Taylor coefficient about $x$ has degree $k$. All coefficients belong to $\mathbb Z_p$, and the Taylor expansion converges for $h\in p\mathbb Z_p$, by Durfee's Theorem 11.11. Hence

$$
y\equiv x\pmod p \quad\Longrightarrow\quad F_e(y)\in p^k\mathbb Z_p.
$$

Indeed, every nonzero term in the expansion at $h=y-x$ contains $h^k$. The ideal $p^k\mathbb Z_p$ is closed.

**2. Choosing the integer.** Choose the unique $m\in\{3,\ldots,p+2\}$ with $-m\equiv x\pmod p$, and put $n=m-1$. Every term with $j\ge m$ vanishes at $-m$. Thus $A=F_e(-m)$ is an ordinary integer. Every term after the initial 1 is divisible by $n$. Since $n\ge2$, we have $A\equiv1\pmod n$ and $A\ne0$. Step 1 gives the ordinary divisibility $p^k\mid A$.

**3. Bounding $k$.** For odd $p$, use $2\le n\le p+1$. The absolute value of term $j$ is at most $n^j$. The binomial theorem then gives

$$
p^k \le |A| \le \sum_{j=0}^{n}n^j \le (1+n)^n
\le p^{2n} < p^{p^2}.
$$

The last inequalities use $n+1\le p+2\le p^2$ and $2n\le2(p+1)<p^2$. Thus $k<p^2$.

For $p=2$, the two test integers are $-3$ and $-4$. Their exact expressions are

$$
F_e(-3)=1-2e_1+2e_2,\qquad
F_e(-4)=1-3e_1+6e_2-6e_3.
$$

The first is odd. The second lies between $-8$ and $7$ and is $1\bmod 3$. Neither is divisible by $16$. Thus $k\le3$, again giving $k<p^2$. This bound at $p=2$ is sharp. The choice of terms $1+\pi_1(x)+\pi_3(x)=(x+2)^3$ gives a triple zero.

**4. Applying the accumulation result.** For odd $p$, the bound $1\le k<p^2$ implies $v_p(k)\le1$. Hence $2v_p(k)+1\le3\le p$, exactly the hypothesis of Durfee's Theorem 11.15. For $p=2$, multiplicities $1$ and $3$ also meet the hypothesis of Theorem 11.15. Multiplicity $2$ is covered by Proposition 11.16. In each case the zero is a limit of simple zeros different from itself. Since $K_p$ is closed and contains every simple zero, it equals their closure and is perfect. $\square$ [Durfee, Theorems 11.14–11.15 and Proposition 11.16](https://github.com/AstroCat93/erdos-404-research/blob/34fbac84c009607b87a970dd72713b95a5cc41bd/note.md?plain=1#L2020-L2049)

## Scope and credit

Durfee already used the nonvanishing of the series at negative integers and proved accumulation for specified multiplicities. The additional step here is to choose a *small* such integer in each residue class and use its ordinary size to rule out all remaining multiplicities. The argument applies to arbitrary infinite words as well as finite sums.

The question whether $K_p$ contains an ordinary **positive** integer for some prime remains separate. Such a point would answer the infinite-sequence part of Erdős problem 404. The proof above provides a statement about $p$-adic limit points.

**Check on the exceptional case.** Proposition 11.16 uses a small enumeration at $p=2$. Its residue calculation also has a hand check. The four consecutive products in its chosen window start at $x+\ell\equiv4\bmod8$. Dividing by the first product gives residues $1,5,6,2\bmod8$, since the successive multipliers are $5,6,7\bmod8$. Replacing a weight $w$ by $-w$ translates the subset sums by $-w$. We may therefore change signs and sort to get $1,2,2,3$. Their subset sums contain every integer from 0 through 8. Multiplying by an odd unit preserves full coverage modulo 8. This verifies the finite step for every sign choice.

## Verification and provenance

The accompanying Lean file defines the actual factorial series. It proves $k<p^2$ whenever the series has an integral Taylor expansion on the residue disc whose coefficients below degree $k$ vanish. It also proves that the cubic word above attains order 3 at $p=2$. Durfee's Theorem 11.11 supplies the expansion, and his accumulation theorems supply Step 4. These imported mathematical results are cited in the written proof. [Lean source](Multiplicity.lean)

The check uses Lean 4.33.1 and Mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`. The toolchain and dependency revisions are pinned in this directory. With [Elan](https://github.com/leanprover/elan) and Git installed, run these commands from the root of this repository.

```sh
cd erdos/404
lake exe cache get Mathlib.NumberTheory.Padics.RingHoms Mathlib.Tactic
lake env lean -DwarningAsError=true Multiplicity.lean
```

Lean prints the axiom dependencies for `FactorialZeros.multiplicity_bound` and `FactorialZeros.sharp_at_two`. Both use only `propext`, `Classical.choice` and `Quot.sound`.

A search of Durfee's main note, his alternate research branch, work linked from Kitamura's repositories, and indexed sources turned up no earlier solution to the all-primes perfection question. The alternate branch gives a multiplicity bound on a specified set at $p=2$. This note has not received external review. [Alternate branch, Lemma 11.6](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/note.md?plain=1#L1966)

## Dimension and positive measure

New preprints by Jacob Branch with OpenAI Codex address conjectures of Nathan Durfee about the set of $p$-adic starts that admit unlimited factorial cancellation. At two we give a full-dimension proof. At every odd prime we give a positive-measure proof, including the primes 3 and 5. The latter result implies a positive density of ordinary integer starts when the required gain grows with the start. Whether a single positive integer start has unlimited gain remains open. The analytic arguments await independent expert review. [Dyadic dimension](dimension-one.md) · [Odd-prime dimension](odd-prime-dimension.md) · [Positive measure and ordinary starts](odd-prime-positive-measure.md) · [Durfee's conjecture and previous results](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/note.md)

[Finite certificate at a fixed start](fixed-start-gate.md) gives $f(1,10007)>10^{32}$. Further notes give [dyadic subsum estimates](dyadic-factorial-subsums.md), [global density bounds](global-density.md), [the low-slope case](global-density-low-slope.md), [weighted root estimates](weighted-roots.md), [random-word roots](random-word-roots.md), and [a five-adic random tail](five-adic-random-tails.md). Selected local claims have Lean proofs. [Shell lift](OddShellLift.lean) · [Signed pairs](SignedPairs.lean) · [Global density lemmas](GlobalDensity.lean) · [Dyadic subsum lemmas](DyadicSubsum.lean)

[Download the paper (PDF)](odd-prime-positive-measure.pdf)
