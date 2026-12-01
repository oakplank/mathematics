# Exact collisions of binary and ternary digit sums

Let $s_b(n)$ be the sum of the digits of $n$ in base $b$. This preprint gives a proposed proof that the count of integers $n<X$ with $s_2(n)=s_3(n)$ is $X^{0.981512763473977611\ldots+o(1)}$. The same exponent holds with $n$ restricted to a fixed arithmetic progression and $s_3(n)$ replaced by $s_3(n+h)$, uniformly for $|h|\le\rho X$ with fixed $\rho<1$ and $0\le n,n+h<X$.

[Paper (PDF)](digit-sum-collisions.pdf) · [Typesetting source](digit-sum-collisions.typ) · [Rational certificate and finite checks](check_collisions.py)

De la Bretèche, Stoll, and Tenenbaum gave 0.981513 as an independence comparison for the unshifted asymptotic-ratio question. The paper here treats exact equality. This is a growth exponent, and a leading constant is still open. [Original comparison, p. 2509](https://www.numdam.org/item/10.5802/aif.3300.pdf#page=4)

Run `python check_collisions.py` with Python 3.10 or later. It encloses the optimizing parameter and the exponent using rational bounds, tests the two Fourier inequalities, and exercises the argument on finite inputs. Rebuild the paper with `typst compile digit-sum-collisions.typ`.

Jacob Branch directed the research. OpenAI Codex developed the proofs and checks. A separate Codex session reviewed the upper and lower bounds. The paper awaits independent human review.
