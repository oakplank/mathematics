# When does a product of fractal random numbers have a density?

Take two or more independent random numbers. Each comes from a self-similar distribution supported on the positive real line. Banaji and Yu asked whether their product has a density when the inputs’ lower correlation dimensions add to more than one. The answer is yes. This means that every set of product values with zero length has probability zero. [Original question](https://arxiv.org/html/2503.07508v3#S4.Thmthm6) · [Paper and Lean proof](https://github.com/oakplank/banaji-yu-product-measures/releases/tag/v1.0.0)

## An example you can build with a coin

Start with the interval $[1,2]$. Toss a fair coin and keep either its left third or its right third. Toss again and keep the corresponding third of the remaining interval. Continue forever. The intervals shrink to one random number $X$.

After $n$ tosses, the interval has length $3^{-n}$. Two independent draws follow the same first $n$ choices with probability $2^{-n}$. Distinct remaining intervals are separated by at least their length. This gives the lower correlation dimension $\log 2/\log 3$, about $0.631$. It measures how often independent draws land close together.

Repeat the construction with fresh tosses to get $Y$. The dimensions for $X$ and $Y$ add to about $1.262$, above the threshold of one. Each input is concentrated on a set of zero length. The product $XY$ has a density.

## What makes the proof work

Taking logarithms changes multiplication into addition. Near an input $x$, the slope of $\log x$ is $1/x$. The proof works at the slopes of the numbers actually drawn. It reserves a random swap of two letters in each input. The remaining choices spread most of the probability across small intervals. For two swaps to reinforce the same frequency, the ratio of the inputs must fall into one of a small collection of intervals. Those events have summably small total error as the scale shrinks. The argument also works with reflections, unequal contraction ratios and exact overlaps. [Seven-page preprint](https://github.com/oakplank/banaji-yu-product-measures/blob/v1.0.0/products-of-measures.pdf)

## Proof and publication

The standalone release includes the expanded Lean statement, all local proof sources, a verifier and its source hashes. The clean build compiled 283 local modules and 155 upstream modules. It checked 670 local axiom reports, two upstream reports and the final theorem with Lean’s kernel checker. Jacob Branch directed the research. OpenAI Codex developed the proof and formalization. Independent specialist review is pending. [Expanded theorem](https://github.com/oakplank/banaji-yu-product-measures/blob/v1.0.0/proof/Statement.lean) · [Verification receipt](https://github.com/oakplank/banaji-yu-product-measures/blob/v1.0.0/verification.json)

The first manuscript and its examples are preserved here. [Earlier PDF](products-of-measures.pdf) · [Typesetting source](products-of-measures.typ) · [Examples](check_examples.py)
