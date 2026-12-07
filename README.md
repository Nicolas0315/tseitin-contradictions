# Tseitin contradictions

This note gives an XOR certificate of unsatisfiability, a parity-query algorithm for finding a violated vertex, and the classical Resolution width argument for expander graphs. It also computes the exact binary rank of the communication matrix for satisfying a subset of the vertex constraints.

## Unsatisfiability and search

Let $G=(V,E)$ be a finite, undirected, connected, loopless graph. Each edge has a variable $x_e\in\mathbb F_2$, and each vertex has a charge $b_v\in\mathbb F_2$. Assume $\bigoplus_{v\in V}b_v=1$. The constraint at $v$ is

$$
\bigoplus_{e\ni v}x_e=b_v.
$$

XOR all the equations. Each edge occurs twice, so the left side is zero and the right side is one. The equations are inconsistent.

Write $r_v(x)=b_v\oplus\bigoplus_{e\ni v}x_e$ for the violation bit at $v$, and let $\delta(S)$ be the set of edges with exactly one endpoint in $S$. Internal edges cancel in pairs, giving

$$
\bigoplus_{v\in S}r_v(x)
=\bigoplus_{v\in S}b_v\oplus\bigoplus_{e\in\delta(S)}x_e.
$$

Starting at $S=V$, split the current set into two nearly equal parts and compute the violation parity of one part with a query on its cut. Exactly one part has odd violation parity. Keep it and repeat. The final singleton is violated, and the process uses at most $\lceil\log_2|V|\rceil$ adaptive parity queries. A query reads the XOR of a chosen set of edge variables.

This bound is exact for deterministic parity decision trees with a vertex label at each leaf. The incidence matrix has rank $|V|-1$, since the XOR of the rows indexed by a nonempty proper set $S$ is the nonzero indicator of its cut. Each column has even parity, so the incidence image is the full even-parity subspace. In particular, for every $v$, the target $b+\mathbf e_v$ is in the incidence image. Any assignment reaching that target violates only $v$ and must reach a leaf labeled $v$. There are at least $|V|$ leaves, which forces depth at least $\lceil\log_2|V|\rceil$.

## Resolution on the CNF encoding

The usual CNF has one clause forbidding each incident-edge assignment that violates a vertex constraint. The initial clause width is at most the maximum vertex degree. Let $n=|V|\ge 4$, and let $\mu(C)$ be the minimum number of vertex constraints that together entail a clause $C$.

Every initial clause has $\mu(C)\le 1$. The empty clause has $\mu=n$. Indeed, any proper subset of incidence rows is linearly independent by the cut argument above, so its equations can be satisfied for every choice of their right-hand sides.

A resolvent has $\mu$ at most the sum of its parents' measures, since the union of their witnessing constraint sets entails it. The first clause $C$ with $\mu(C)\ge n/3$ therefore has $\mu(C)\le 2n/3$. Choose a minimum witnessing set $S$ for $C$. For each $e\in\delta(S)$, let $v$ be its endpoint in $S$. By minimality, some assignment satisfies $S\setminus\{v\}$ and falsifies $C$. It must violate $v$. Flipping $x_e$ then satisfies all of $S$, so it must change the truth of $C$. This requires $x_e$ to occur in $C$.

Consequently, every refutation contains a clause of width at least $|\delta(S)|$ for some $S$ with $n/3\le |S|\le 2n/3$. For bounded-degree edge expanders this gives width $\Omega(n)$. The width–size theorem then gives refutation size $2^{\Omega(n)}$ because the initial width is bounded and the number of edge variables is $O(n)$. [Ben-Sasson and Wigderson, *Short Proofs Are Narrow — Resolution Made Simple*](https://doi.org/10.1145/375827.375835).

## Exact binary rank of a partial-constraint matrix

Partition $E$ into $E_A$ and $E_B$, and choose a vertex subset $S$. Let $A$ and $B$ be the matrices of the vertex constraints restricted to rows in $S$ and columns in $E_A$ and $E_B$, respectively. Rows of the communication matrix are assignments $x_A$, columns are assignments $x_B$, and its entries are

$$
M(x_A,x_B)=\mathbf{1}\{Ax_A+Bx_B=b|_S\}.
$$

Here binary rank means the minimum number of pairwise disjoint all-ones rectangles that partition the 1-entries. Set $U=\operatorname{im}A$ and $W=\operatorname{im}B$. The exact rank is

$$
\operatorname{br}(M)=
\begin{cases}
0, & b|_S\notin U+W,\\
2^{\dim(U\cap W)}, & b|_S\in U+W.
\end{cases}
$$

Each $a\in U\cap(b|_S+W)$ contributes the nonempty rectangle
$\{x_A:Ax_A=a\}\times\{x_B:Bx_B=b|_S+a\}$.
These rectangles have pairwise disjoint row and column sets, and cover the 1-entries. Selecting a 1-entry from each rectangle gives an identity submatrix, so every all-ones rectangle covers at most one selected entry. The intersection that indexes the rectangles is empty or a translate of $U\cap W$.

If $S$ is proper, the restricted incidence matrix has row rank $|S|$, so the formula simplifies to $2^{\operatorname{rank}A+\operatorname{rank}B-|S|}$, with ranks taken over $\mathbb F_2$. For $S=V$ and odd total charge the matrix is zero.

## Related research notes

- The violation map $x\mapsto r(x)$ is affine and needs zero AND gates with free XOR and constants. The cited multiplicative-complexity separations concern quadratic and bilinear maps. [quadratic-mc-gap](https://github.com/ObuchiYuki/quadratic-mc-gap), [bilinear-mc-gap](https://github.com/ObuchiYuki/bilinear-mc-gap)
- In Walsh character notation the cut identity is $\prod_{v\in S}(-1)^{r_v(x)}=(-1)^{\bigoplus_{v\in S}b_v}(-1)^{\bigoplus_{e\in\delta(S)}x_e}$. It follows by multiplying characters. [fourier-bounded-depth](https://github.com/ObuchiYuki/fourier-bounded-depth)
- Each violation bit is an affine polynomial over $\mathbb F_2$. For odd total charge, the indicator that all vertex constraints hold is represented by the zero polynomial. [demorgan-probabilistic-degree](https://github.com/ObuchiYuki/demorgan-probabilistic-degree)
- The search procedure uses adaptive parity queries, and the same edge can occur in multiple queries. The syntactic read-once branching-program results in the cited note concern other functions. [syntactic-parity-bp-lower-bounds](https://github.com/ObuchiYuki/syntactic-parity-bp-lower-bounds)
- The binary-rank calculation uses the disjoint rectangle partition definition also used in the Watson conjecture study. [watson-binary-rank](https://github.com/ObuchiYuki/watson-binary-rank)

## Reproduce the finite checks

Run `python3 verify.py` with Python 3.10 or newer. The script enumerates connected labeled simple graphs on two to four vertices, all odd charge vectors, and all edge assignments. For each graph and charge it also checks the matrix rank formula over all vertex subsets and edge partitions. The finite checks complement the proofs above.
