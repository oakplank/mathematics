# The eight-element antipodal inequality for additive 2-matroids

Jacob Branch (@oakplank) · Research preprint · 30 November 2026

**Theorem.** Let $\mathcal I$ be an additive 2-matroid on eight elements. Let $F_j$ be the family of feasible $j$-sets whose complements are also feasible. Then

$$
4|F_4|\ \ge\ 5|F_3|.
$$

The constant is sharp even at rank five. The proof below uses a finite calculation with two exhaustive implementations. It implies all three clauses of Xie–Xu Conjecture 4.4 for every rank-five system, with no bound on the number of elements.

There is a probability interpretation of the unweighted conclusion. Shuffle the ground set and reveal one element at a time. Let $p_j$ be the chance that the first $j$ elements form a feasible set. Since every subset of a feasible set is feasible, $p_{j+1}/p_j$ is the chance that the next draw keeps the set feasible, given that it is feasible now. Where these ratios are defined, the theorem says they can only decrease as $j$ grows.

## Reduction to pairs of triples

A feasible set is a member of $\mathcal I$. The family is nonempty and closed under taking subsets. Its augmentation axiom says that if $S,T$ are feasible and $|T|\ge |S|+2$, some $x\in T\setminus S$ makes $S\cup\{x\}$ feasible. This is the additive convention in the original conjecture. [Xie and Xu, §4](https://arxiv.org/html/2408.09152v2#S4)

Write $V$ for the eight-point ground set. A balanced partition is an unordered pair $p(Q)=\{Q,V\setminus Q\}$ with $|Q|=4$. Let $B$ consist of the balanced partitions with both parts feasible. Put $m=|B|$. Each partition contributes two different sets to $F_4$, so $|F_4|=2m$.

We first treat $B$ as an arbitrary subfamily of the 35 balanced partitions. For each triple $S$, define its extension set

$$
X_B(S)=\{x\in V\setminus S:p(S\cup\{x\})\in B\}.
$$

If $B$ comes from $\mathcal I$ and $S\in F_3$, then $V\setminus S$ is feasible. For every $x\notin S$, the complement of $S\cup\{x\}$ lies in $V\setminus S$ and hence is feasible. Thus $x\in X_B(S)$ if and only if $S\cup\{x\}$ is feasible.

Two restrictions now follow directly from the axioms.

1. For $S,T\in F_3$, augment $S$ toward the feasible five-set $V\setminus T$. This gives $X_B(S)\setminus T\ne\varnothing$. Exchanging $S,T$ gives the condition in the other direction. Taking $T=S$ shows $X_B(S)\ne\varnothing$.
2. Suppose $S,T\in F_3$ are disjoint and write $V\setminus(S\cup T)=\{x,y\}$. The set $S\cup\{x\}$ lies in $V\setminus T$, and $T\cup\{y\}$ lies in $V\setminus S$. Both are feasible. Interchanging $x,y$ gives the other partition. Hence $x,y\in X_B(S)$.

Form a graph $G(B)$ on the triples with $X_B(S)\ne\varnothing$. Join distinct $S,T$ when both directed conditions in item 1 hold and, if disjoint, both partitions in item 2 belong to $B$. A clique is a set of vertices in which each two are joined. The argument proves that **$F_3$ is a clique of $G(B)$**. This implication holds even if the original rank exceeds five. It discards all constraints on lower faces and several constraints on triples. Discarding them can only increase the bound we must prove.

## Finite lemma

For every family $B$ of balanced partitions of eight labelled points, each clique $C$ in $G(B)$ satisfies

$$
5|C|\le 8|B|. \tag{1}
$$

Here are two finite proofs by enumeration. Each source file contains its full calculation and uses integer arithmetic. The first is a short replay. The second checks the deduction again from the subset and augmentation conditions.

### First enumeration

Fix two labels $6,7$. Of the 35 partitions, 15 put $6,7$ together. Record these as a graph $g$ on the six remaining labels by recording the two companions of $6,7$. Each of the other 20 partitions has three companions of 7 among those six labels. Record those triples as $t$. The pair $(g,t)$ uniquely specifies a labelled $B$.

For the distinguished unordered pair, minimise the edge mask of $g$ under the 720 permutations of the six labels. Then minimise the mask of $t$ under the permutations preserving that graph and under swapping the distinguished points. This gives a unique key for the family with its distinguished pair. Do this for all 28 choices of the pair and take the smallest key. Every permutation of eight points consists of a choice of image pair followed by a permutation preserving the pair. It follows that these final keys classify all $B$ up to relabelling.

The program considers every canonical $g$ and every canonical $t$ for that $g$. It keeps the pair if it attains the smallest key. For each retained representative, it searches $G(B)$ for a clique of size $\lfloor8m/5\rfloor+1$. A proper coloring uses different colors at adjacent vertices. Thus a clique has at most one vertex per color. At each search node, a greedy coloring gives an upper bound. The program visits vertices in reverse color order. When it includes a vertex, only its neighbours remain eligible. The alternative branch removes it. The program prunes only when too few vertices or colors remain. This covers every possible clique of the requested size.

A separate count in this enumeration checks the number of labelled families. Let $a$ count the permutations preserving the representative and its distinguished pair. Let $t_0$ count the pairs attaining its canonical key. These pairs form exactly the orbit of the distinguished pair under the automorphisms of $B$. The number of labelled copies of $B$ is therefore $8!/(a t_0)$. For every $m=0,\ldots,35$ the sum of these counts was $\binom{35}{m}$. The calculation tested **914,864 representatives**, representing **34,359,738,368 labelled families**, and found zero oversized cliques. [Source](check_eight.cpp) · [Output by $m$](check_eight.out)

### Independent interval enumeration

The second program also handles ground sets of size $2k=2,4,6$. On $2k$ points it uses $(k-1)$-sets in place of triples. For a pair $S,T$ of these sets, mark a $k$-set as forced if it lies in $V\setminus S$ or $V\setminus T$. If a balanced partition has both sides forced, it must be in $B$. A directed augmentation from $S$ toward $V\setminus T$ also requires $B$ to contain at least one partition $p(S\cup\{x\})$ for $x\in(V\setminus T)\setminus S$. The other side lies in $V\setminus S$, so this is a necessary condition. The verifier constructs these conditions by inspecting the two sides of each partition. A failed condition excludes the pair. A failed condition with $S=T$ excludes that vertex.

For $L\subseteq B\subseteq U$, any selection of small sets satisfying the conditions at $B$ also satisfies them at $U$. Adding a partition only helps a positive requirement. To certify every $B$ in the interval, it therefore suffices to prove that at most

$$
\left\lfloor\frac{2k|L|}{k+1}\right\rfloor
$$

small sets can be selected at $U$. The program groups the eligible vertices into classes of mutually incompatible vertices. At most one can be selected per class. When the class count gives the bound, the whole interval passes. Otherwise the program splits on an optional partition. At a singleton interval it can branch on a vertex $v$. Either omit $v$, or use it and remove all vertices incompatible with it, reducing the remaining allowance by one. Both branches must pass. The recursion ends when the vertex count fits the allowance or the graph has no conflicts. This is an independent-set calculation in the conflict graph.

For eight points, label each partition by the triple that shares a part with point 7. Twenty triples omit point 6. The verifier enumerates the orbits of the $2^{20}$ subsets of those triples under permutations of points 0 to 5. It visits each orbit by repeatedly applying each of the five adjacent swaps, which generate all six-point permutations. For each representative it leaves the remaining 15 partitions free and certifies their whole Boolean cube. Multiplying by its orbit size accounts for the first 20 coordinates. Within an interval with $d$ optional partitions, exactly $\binom dj$ members have size $|L|+j$. These counts must sum to $\binom{35}{m}$ at every $m$. For $2,4,6$ points the verifier begins with the entire cube.

The independent run checked 2,136 six-point hypergraph orbits. It finished with 54,228,561 certified intervals and recovered all 34,359,738,368 labelled families. It also checked every family at the three smaller even sizes. Requiring at most 55 compatible triples in the full eight-point family deliberately fails: all 56 are compatible. [Independent source](verify_intervals.cpp) · [Replay output](verify_intervals.out)

This proves (1). Substituting $C=F_3$ and $|F_4|=2|B|$ gives the eight-point theorem. In the rank-five uniform system, all sets of size at most five are feasible. Here $|F_3|=56$, $|F_4|=70$, and both sides are 280.

## Consequences for the coefficient sequence

For any size $2s$, the middle antipodal inequality is $s|F_s|\ge(s+1)|F_{s-1}|$. The November paper gives analytic proofs for $2s=2,4,6$. The interval verifier also proves those three cases directly. [November reduction](https://github.com/ipitchford/dependence-ultra-log-concavity/blob/main/supplement/rank_four_reduction.md)

For an additive 2-matroid on $n$ points and weights $w_v\ge0$, let $A_j$ be the sum of $\prod_{v\in S}w_v$ over its feasible $j$-sets. Suppose first that all weights are positive. Give each feasible set probability proportional to its product of weights. Fixing some coordinates to zero deletes those points. Fixing a set $P$ to one contracts it: the remaining feasible sets are exactly the $S$ with $P\cup S$ feasible and with the deleted points absent. For a positive-probability conditioning, $P$ is feasible. The conditioned family is a nonempty downset. Applying augmentation to $P\cup S,P\cup T$ proves the axiom in the conditioned family. Its rank cannot increase.

In any such conditioning onto $2s$ free points, the two probabilities of complementary feasible sets multiply to the same constant: each free point occurs in exactly one of them. An infeasible part gives product zero. Consequently the normalized antipodal comparison is precisely

$$
\frac{|F_s|}{\binom{2s}s}\ \ge\
\frac{|F_{s-1}|}{\binom{2s}{s-1}},
$$

which is equivalent to $s|F_s|\ge(s+1)|F_{s-1}|$.

If the original rank is at most five, the comparisons through eight points follow from the finite lemmas. On $2s\ge10$ points, the complement of an $(s-1)$-set has size $s+1\ge6$. It cannot be feasible. Thus $F_{s-1}$ is empty and the comparison holds. If instead $n\le9$ with arbitrary rank, at most eight points remain in every positive even-sized conditioning. This proves the conditional antipodal-pairs property in both cases. Rank support is an interval because every subset of a feasible set is feasible. Kahn and Neiman's Theorem 1 now gives ultra log-concavity in the original ambient order $n$. Continuity of the polynomial inequalities extends the conclusion to weights equal to zero. [Kahn and Neiman, Theorem 1](https://arxiv.org/pdf/0907.0243)

In particular, for rank at most five, or for $n\le9$ at any rank,

$$
k(n-k)A_k^2\ \ge\ (k+1)(n-k+1)A_{k-1}A_{k+1}
\qquad (1\le k<n).
$$

With every weight equal to one this gives clause (iii) on the stated classes. Dividing by $n-k$ gives a factor $(n-k+1)/(n-k)>1$ on the right, which implies clause (ii). Dividing that inequality by $k$ gives clause (i).

In arbitrary rank, discard all feasible sets larger than five. The truncated family still satisfies augmentation because the set supplied by the original axiom is strictly smaller than the larger of the two given sets. The ground set and $A_0,\ldots,A_{\min(5,n)}$ are unchanged. Hence the same weighted inequalities hold for $1\le k\le\min(4,n-1)$. In particular, for every $n\ge5$,

$$
4(n-4)A_4^2\ \ge\ 5(n-3)A_3A_5.
$$

The eight-point argument leaves the higher indices of unrestricted systems open.

## Replay

From this folder, run the following command with Python 3.10 or later and a C++14 GCC compiler. The script builds both verifiers in a temporary directory, runs all cases and compares both outputs to the recorded text files.

```sh
python3 -I -B -u replay.py --all
```

The same script without `--all` checks the original ten-point system, its two minimum repairs, the eight-point obstruction, the equality case and a held-out rank-five system. [Replay script](replay.py)

A separate review checks the orbit counts without using either search. For each permutation of the eight points, let $d_1,\ldots,d_t$ be its cycle lengths on the 35 balanced partitions. A fixed family is a union of whole cycles, so its size generating polynomial is $\prod_i(1+x^{d_i})$. By Burnside's lemma, the average over all $8!$ permutations counts the orbits at each size. All 36 coefficients agree with the first search. The review also tests every positive-probability conditioning with a positive even number of free points in one eleven-element rank-five system. Run `python3 -I -B review.py` from this folder. [Review checker](review.py)

## Limit of the method

On ten points there is a rank-six additive 2-matroid with 32 feasible four-sets and 32 feasible five-sets whose complements are feasible. Thus the corresponding comparison would require $160\ge192$. This example satisfies all three coefficient inequalities. The unrestricted conjecture remains open. [Construction and proof](ten-point-example/proof.md)

## Acknowledgments

Xie and Xu posed the conjecture. Pitchford’s November release supplied the conditional reduction and the rank-four case. Kahn and Neiman proved the implication from the conditional antipodal-pairs property to ultra log-concavity. Jacob Branch directed this investigation. OpenAI Codex (GPT-6.2 Astra) derived the reduction, wrote both enumerators in the same research session and prepared the manuscript. Independent human review is pending. [Xie and Xu](https://arxiv.org/html/2408.09152v2#S4) · [Pitchford’s release](https://www.evidencepress.org/releases/dependence-ultra-log-concavity/) · [Kahn and Neiman](https://arxiv.org/abs/0907.0243)
