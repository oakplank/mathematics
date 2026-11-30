# A ten-point counterexample to the middle antipodal inequality

**Theorem.** There is an additive 2-matroid of rank six on ten points with
$$
|F_4|=32,\qquad |F_5|=32,\qquad 5|F_5|=160<192=6|F_4|.
$$
Here $F_j$ counts the feasible $j$-sets whose complements are feasible. The example satisfies all three coefficient inequalities in Xie–Xu Conjecture 4.4. More generally, the ratio of the two middle antipodal counts can tend to zero in systems that satisfy the weighted form of all three clauses. [Xie and Xu, §4](https://arxiv.org/html/2408.09152v2#S4)

## The ten points

Take four disjoint pairs $\{x_i,y_i\}$, $1\le i\le4$, and two more points $a,b$. Use these rules for a feasible set.

* It contains at most one of $a,b$.
* If it contains $a$, it takes at most one point from each pair.
* If it omits $a$, it may take both points from at most one pair.

These rules specify every subset, including all lower levels. The family contains the empty set and is closed under taking subsets. A set containing $a$ has size at most five. A set with $b$, both members of one pair and one member of each other pair has size six. Six is the rank, the largest feasible size.

## Proof of augmentation

Use a graph with vertices $u,v,w,z_1,\ldots,z_4$. Give its edges the labels
$$
a=uv,\qquad b=uw,\qquad x_i=uz_i,\qquad y_i=z_iv.
$$
The edge $b$ ends at a leaf. Every cycle uses two different paths from $u$ to $v$. The available paths are the single edge $a$ and the four paths $x_i,y_i$. Thus the feasible sets above are exactly the **forests that avoid containing both $a$ and $b$**. A forest is an edge set with no cycle.

Take feasible $S,T$ with $|T|\ge |S|+2$. If $S$ contains one of $a,b$, remove its partner from $T$ if present. Otherwise keep $T$ as it is. The resulting forest $T'$ has more edges than $S$. Some edge $x\in T'$ joins two different connected components of $S$. Indeed, if every edge of $T'$ stayed within a component, each component on $h$ vertices could contain at most $h-1$ of its edges. Summing this bound gives $|T'|\le |S|$. Hence $x\in T\setminus S$ and $S+x$ is a forest. The choice of $T'$ also ensures that $S+x$ avoids the forbidden pair. This proves the full additive axiom.

The same argument works for an arbitrary ordinary matroid with one forbidden pair. Use ordinary matroid augmentation from $S$ toward $T'$. Checking only gaps of exactly two would also suffice for a downset, since one can first shrink $T$ to a feasible subset of size $|S|+2$.

## Counting the two kinds of splits

The two markers must lie on opposite sides of every feasible split. In a five/five split the side with $a$ must take exactly one point from each pair. Each of its $2^4=16$ choices leaves a feasible complement. These are 16 **unordered** splits. Each contributes two five-sets to $F_5$.

In a four/six split the six-side cannot contain $a$. The four-side takes $a$ and one point from each of three pairs. There are four choices of omitted pair and $2^3$ choices of points. The six-side contains $b$ and doubles exactly the omitted pair. This gives all 32 members of $F_4$.

For example, $\{a,x_1,x_2,x_3\}$ has complement $\{b,y_1,y_2,y_3,x_4,y_4\}$. Exactly $x_4$ and $y_4$ extend the four-side to a balanced split. More generally each of the 32 four-sides has two such extensions, and each of the 16 balanced splits receives four extensions. The eight-point compatibility conditions hold for every selected pair of four-sets because they come from this same feasible family.

The [eight-point lemma](../paper.md) proves the comparison for even ground sizes through eight. Rank at most five makes $F_4$ empty on ten points. Thus ten is the first possible even size of failure, and six is its smallest possible rank. The uniform rank-six system on ten points gives $(|F_4|,|F_5|)=(210,252)$ and equality at 1,260.

## Failure in every larger even size

Take $t\ge1$ pairs in the same construction. The preceding graph proof applies without change. The ambient size is $n=2t+2$, the rank is $t+2$, and the middle index is $k=t+1$. Splitting the markers gives
$$
 |F_t|=t2^{t-1},\qquad |F_{t+1}|=2^{t+1}.
$$
The proposed comparison reduces to $4(t+1)\ge t(t+2)$. It fails for every integer $t\ge4$. Even the comparison $|F_{t+1}|\ge|F_t|$ fails for every $t\ge5$. The unnormalized ratio is $4/t$. After dividing each count by its ambient binomial coefficient, the middle-to-adjacent ratio is $4(t+1)/(t(t+2))$, which also tends to zero.

## Consequences for Conjecture 4.4

Let $i_j$ count all feasible $j$-sets. In the ten-point example the positive part of the sequence is
$$
 (1,10,44,108,152,112,32).
$$
For general $t$, sets taking at most one point from each pair have generating polynomial $D=(1+2z)^t$. Sets doubling exactly one pair have polynomial $H=t z^2(1+2z)^{t-1}$. With or without $b$, a set omitting $a$ can use either type. A set containing $a$ uses only the first. The resulting polynomial is $(1+z)(D+H)+zD$.

At the open rank-six index $j=5$, the strongest coefficient inequality in ambient size ten gives
$$
 5\cdot5\cdot112^2-6\cdot6\cdot152\cdot32=138{,}496>0.
$$
At indices $1,2,3,4$ its margins are $20,1816,30928,131136$. At index six the next coefficient is zero, and the remaining inequalities hold by the trailing zeros. Dividing the strongest inequality
$$
 j(n-j)i_j^2\ge(j+1)(n-j+1)i_{j-1}i_{j+1}
$$
by $n-j$ implies clause (ii), and then division by $j$ implies clause (i).

In fact **every member of the infinite family satisfies all three clauses**, even with arbitrary nonnegative product weights. The graph forests form one ordinary matroid. The subsets avoiding the single pair $\{a,b\}$ form a second ordinary matroid, with capacity one on that pair and no further restrictions. Our family is their intersection. Schweitzer's Corollary 1 gives ambient-order ultra log-concavity for the counts in any intersection of two ordinary matroids. For positive weights $w_e$, apply his Theorem 1 with $q=\exp(-1)$. Add $\sum_{e\in S}\log w_e$ to the first matroid valuation. This additive term preserves its exchange inequalities and supplies the factor $\prod_{e\in S}w_e$. Taking limits permits zero weights. The finite verification for the ten-point unweighted example is independent of this imported result. [Schweitzer, Theorem 1 and Corollary 1](https://arxiv.org/html/2608.23262v1)

Kahn and Neiman's Theorem 1 deduces ultra log-concavity from the conditional antipodal-pairs property and contiguous rank support. In positive product weights each feasible complementary pair has the same product of weights, namely the product over the whole ground set. Thus the ten-point system fails their sufficient condition even after any positive reweighting. It satisfies the coefficient conclusion. The general rank-six coefficient inequality at index five, and the unrestricted clauses of Conjecture 4.4, remain open in this work. [Kahn and Neiman, Theorem 1](https://arxiv.org/pdf/0907.0243)

## Checks and provenance

The [direct checker](verify.py) constructs the family from the three rules, counts every complementary pair, and checks the original augmentation axiom for every eligible ordered pair. The [review checker](review.py) builds the family independently from graph cycles and from all 48 maximal faces. It checks the rank gap on every restriction and the antipodal inequality on every positive-probability even conditioning. The ten-point result has a counting proof independent of the programs. The eight-point finite lemma is used for the minimality assertion.

Jacob Branch directed this investigation. OpenAI Codex derived the example and prepared the proof and checks. Independent human review is pending.
