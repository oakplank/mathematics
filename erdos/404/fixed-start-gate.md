# A fixed starting factorial and the prime 10,007

Jacob Branch (@oakplank), with proof development and checks by Codex. Research note, 29 November 2026.

There is a finite sum of distinct factorials, with smallest term $1!$, divisible by $10007^K$ for

$$K=\sum_{j=1}^{8}10007^j=100571424029809492974763269405600.$$

The certificate passes at most 20,014 entries from each list to the next. It does not enumerate the $10007^8$ target residues. Durfee's Theorem 3.9(c) converts one finite covering result into the displayed bound. His table gives single-block computations for primes through 97. The finite exponent here leaves open whether this fixed start works at unbounded depth. [Durfee's reduction and table](https://github.com/AstroCat93/erdos-404-research/blob/432021f5dd22008ad3982d08797e7d3fa1c62c26/note.md#L374-L403)

## How to certify every residue

Write $p=10007$. Durfee's block consists, up to a common invertible factor and reversal, of the weights $(-1)^i/i!$ for $0\le i<p$. For each $0\le d<8$ we reserve two disjoint sets of positions. From each set we generate a list of actual subset sums divisible by $p^d$. After division by $p^d$, let $S_d,T_d$ be their sets of residues modulo $p$. The test is $|S_d|+|T_d|>p$. For any desired digit $t$, the sets $S_d$ and $t-T_d$ then intersect. Hence the two sets of positions can add any digit at place $d$ while preserving every lower digit. All sixteen sets of positions are disjoint. Processing the digits in increasing order therefore gives a subset for every target modulo $p^8$.

To generate a list for digit $d$, start with $2^d$ disjoint groups of 15 positions. At a leaf, enumerate binary subsets and keep the first $2p$ values. At each merge, use one entry from each child and keep pairs whose current digits sum to zero modulo $p$. Add and divide by $p$, retaining at most $2p$ outputs. All divisions are exact at the current residue precision. Truncating lists may cause a test to fail. Each retained entry still represents a subset on its assigned positions. A fixed permutation of the weights chooses the groups. The size test certifies whether that permutation worked.

| Digit $d$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| First set | 8826 | 8633 | 8613 | 8688 | 8644 | 8647 | 8628 | 8615 |
| Second set | 8705 | 8677 | 8648 | 8685 | 8680 | 8680 | 8649 | 8639 |

The 7,650 positions fit inside one block. Durfee's argument starts with $1!+(p-1)!\equiv0\pmod p$ by Wilson's theorem. Each block can correct the next valuation jump until the first jump exceeding eight. Correcting its first eight digits gives $K$ by Legendre's factorial valuation formula. The certificate proves existence and does not list the terms of the final sum.

## Reproduction

```sh
python erdos/404/gate_digits.py 257 3
python erdos/404/gate_digits.py 10007 8
python erdos/404/check_gate_digits.py
```

The first command tests a smaller prime. The [main checker](gate_digits.py) uses the inverse factorials. The [independent checker](check_gate_digits.py) computes rising factorials at an actual multiple of $p^8$, builds its lists separately, and checks the digit counts. It also checks small gates by direct enumeration and constructs a sum starting at $1!$ that is divisible by $7^{56}$.
