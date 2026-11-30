# Erdős #400 · Factorial divisibility and the largest possible excess

Jacob Branch ([@oakplank](https://github.com/oakplank)). Public research preprints, November 2026. Independent specialist review is pending.

Let $g_k(n)$ be the largest value of $a_1+\cdots+a_k-n$ for positive integers with $a_1!\cdots a_k!\mid n!$. For example, $7!\,6!=10!$, so $g_2(10)\ge3$. Erdős and Graham asked how large this excess can be, and what happens at typical inputs and on average. [Original book, p. 77](https://mathweb.ucsd.edu/~ronspubs/80_11_number_theory.pdf#page=73) · [Problem and discussion](https://www.erdosproblems.com/forum/thread/400)

## The sharp uniform bound

For every $n\ge2$, $g_2(n)\le (22/\log 524928)\log n$. Equality occurs only at $n=524928$, with unordered pair $\{230111,294839\}$. Noam Elkies reported the pair in 2013 and Scott Carnahan tabulated it. This paper proves global optimality and uniqueness. The constant is the infimum for the strict inequality printed in the original book. [Paper (PDF)](uniform-constant.pdf) · [Paper source and proof](uniform-constant.md) · [Lean theorem](SharpUniform.lean) · [Independent integer checker](check_uniform_constant.py) · [Elkies and Carnahan](https://mathoverflow.net/questions/137920/how-ab-can-grow-when-ab-mid-n#comment356396_138124)

## Two factors with a power saving

The coefficient rises from 1.337 to 1.361. In every sufficiently large interval $[X,2X]$, at most $O(X^{1-\delta})$ inputs fail $g_2(n)\ge1.361\log n$, for some fixed $\delta>0$. The proof gives no usable starting cutoff. [Paper (PDF)](logarithmic-exceptions/power-saving.pdf) · [Proof and checks](logarithmic-exceptions/proof.md)

The appendix also gives a power saving for every fixed $k\ge2$ below the earlier coefficient $3(k-1)/\log12$. The threshold can be computed explicitly in principle for two factors at every coefficient below $1.13188714\ldots$. [General and effective variants](logarithmic-exceptions/exceptions.md)

## What happens at large inputs?

- **Almost every input and the average.** We give a proof of $g_2(n)\ge1.337\log n$ on a set of natural density one. The normalized summatory lower limit is at least 1.337. Sam Korsky announced $3/\log12=1.2072888\ldots$ and Eric Li proved that density-one lower coefficient. The existence and exact value of the typical or average limit remain open. [Paper (PDF)](density-entropy.pdf) · [Proof](density-entropy.md) · [Numerical checks](check_density_entropy.py) · [Li, Theorem 1.1](https://arxiv.org/html/2606.23661v2)
- **Largest values along a subsequence.** The two-factor upper limit of $g_2(n)/\log_2 n$ is exactly one. For three factors we obtain a lower bound of $1.8963631\ldots$ for the corresponding upper limit, against an upper bound of two. [Two-factor proof](pointwise-constant.md) · [Three-factor proof](three-factor-limsup.md)
- **Small values.** For each fixed excess the exceptions eventually form explicit prime-power families. A separate estimate controls thresholds that grow with the input. [Fixed thresholds](fixed-excess.md) · [Multiplicity](fixed-excess-multiplicity.md) · [Excess one](g2-one.md) · [Growing thresholds](growing-excess.md)
- **Proofs used in the density estimate.** The fixed-prime digit estimates and large-prime sieve are in the first note. The later notes introduce mixed digit blocks and a congruence at five. The 1.26 note also proves an improvement for every fixed number of factors. [Digit estimates and sieve](density-improvement.md) · [Mixed blocks](mixed-block.md) · [Five-adic step and general $k$](density-five.md)
- **Related representation problem.** The typical minimum number of powers of two or three needed to sum to $n$ is $(0.3444956653\ldots+o(1))\log n$. [Powers of two or three](../../additive-number-theory/sums-of-powers-of-two-or-three/README.md)

## Verification

From this folder, with Lean 4 tooling installed, run:

~~~sh
lake exe cache get
lake build
python check_uniform_constant.py
python check_density_entropy.py
python check_growing_excess.py
~~~

The first two commands use the committed mathlib revision. Lean checks the full uniform theorem, including the finite part through its compiled evaluator. The density, subsequence, and exceptional-set theorems have written proofs. Their Python checkers verify finite arithmetic and examples. Logs are natural unless a base is shown.


## Acknowledgments

Jacob Branch directed the research. OpenAI Codex helped derive the proofs, implement the checks and write the papers.
