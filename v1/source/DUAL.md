# The two prices and the limiting inequality

Let $d=2$ or $3$, and let $L_n$ be the least total Euclidean length of edges pairing $n$ independent uniform points of $[0,1]^d$, with even $n$. We use the usual almost sure limit $L_n/n^{1-1/d}\to C_d$, in the normalization of catalogue entries 113a and 113b. The reference papers and the two exact versions of the construction we build on are listed in README.md.

## Finite sets

For each point $u$ let $r_u$ be its nearest distance and $D_{uv}=|u-v|$. Fix $(a,c)=(17/20,3/4)$ or $(7/10,63/100)$ respectively. Use the capped vertex price
$$
h_u=\min_{v\ne u}(D_{uv}-a r_v),\qquad y_u=\min(c r_u,(a r_u+h_u)/2).
$$
Then $r_u/2\le y_u\le c r_u$, since $r_v\le D_{uv}$. Testing the two minima against each other gives $y_u+y_v\le D_{uv}$. A mutual nearest pair has $y_u=r_u/2$ at both ends.

Take all triples $T$ for which the middle internal edge length is strictly smaller than every distance to the outside. These are disjoint. Each triple is a connected component at its own threshold in the graph connecting distances at most that threshold. Two intersecting components at ordered thresholds must be nested and here have the same size. This is the single-linkage triple selection in the two submissions by Tiruviluamala.

For a real $q$ write $[q]_+=\max(0,q)$. For an edge from $u\in T$ to $v\notin T$ put $D=D_{uv}$. Define the original charge $z_T$ and the revised charge $z'_T$ by
$$
\begin{aligned}
\Phi(D,r)&=\min\{D/2,\max((1-c)D,((1-a)D+ar)/2)\},\\
z_T&=\left[\min_{u\in T,\ v\notin T}(\Phi(D,r_u)-y_u)\right]_+,\\
z'_T&=\left[\min_{u\in T,\ v\notin T}(\min(D/2,D-y_v)-y_u)\right]_+ .
\end{aligned}
$$
In the second and third lines $D$ varies with the edge. Since $y_v\le\min(cD,((1+a)D-ar_u)/2)$, we have $z'_T\ge z_T$ for every triple.

On an edge crossing no positively priced triple use the vertex inequality. If it crosses just one positive triple use the $D-y_v$ restriction. If it crosses two, use the $D/2$ restriction at each end. These exhaust the cases by disjointness. Each odd triple must have a matching edge leaving it. Summation gives a deterministic inequality for any perfect matching $M$,
$$
\operatorname{length}(M)\ \ge\ \sum_u y_u+\sum_T z_T+\sum_T (z'_T-z_T).
$$
The three quantities on the right are nonnegative. They are the only three terms being combined. They need no independence. The last two may be earned by exactly the same triple. Dropping the half-distance guard is unsafe. On the line with coordinates $0,1,3,13,15,16$, the unrestricted charges on the two triples can spend the same slack twice. The included test compares to the exact combinatorial minimum using 70-digit decimal distances.

## Local limit

Rescale the sample to a cube of volume $n$. Divide the inequality by $n$ and take expectations. The left side for the optimal matching tends to $C_d$. To see uniform integrability, partition the unscaled cube into $\lceil n^{1/d}\rceil^d$ equal small cubes. Visit their centers in a face-adjacent snake order and detour to all points from their centers. The resulting path has length $O(n^{1-1/d})$ deterministically. Shortcut and pair consecutive points. Thus the usual matching limit also applies in mean.

In the intensity-one Poisson limit, $\mathbb E^0$ means that the origin is a tagged point with an independent ordinary Poisson process elsewhere. For each triple use the unique anchor where its two shorter edges meet, breaking ties on the null set arbitrarily. Write $\lambda(f)$ for the expected sum of a triple score per unit volume of anchors. Equivalently, insert the anchor at the origin and integrate two other inserted locations, keeping their unique order. Then
$$
C_d\ge\mathbb E^0 y_0+\lambda(z)+\lambda(z'-z).
$$

For details, first keep only vertex terms with nearest distance at most $M$, and triples whose middle length and the three distances to a nearest outsider are at most $M$. A retained vertex price only needs candidates within $M/(1-a)$ and their nearest distances, determined in twice that radius. For retained triples an outsider at distance at most $M$ from each given vertex bounds its crossing minimum from above by $M/2$ before subtracting $y_u$. No distance greater than $M/(1-c)$ can improve either minimum since both expressions before subtracting $y_u$ are at least $(1-c)D$. The prices of the retained outsiders depend on a further fixed neighborhood by the same vertex argument, using the incident edge as an upper bound on nearest distance. All these conditions and scores are bounded local functions for fixed $M$.

Keep anchors farther from the boundary than this fixed range. The retained interior fraction tends to one. In any fixed neighborhood the remaining points have binomial counts converging in total variation to the appropriate Poisson counts and the same conditional position law. The normalized factors for one and three insertions tend to one, since $n(n-1)(n-2)/n^3\to1$. The ordered location integrals for truncated triples have bounded support. Passing to the limit at fixed $M$ and then increasing $M$ proves the assertion by monotone convergence. This also explains the insertion formula used below. In the Poisson process, conditioning on the count in a bounded window, summing over ordered distinct positions and canceling the falling factorial against the Poisson factorial gives the same integral with an independent process remaining. Nonnegative truncations extend it to unbounded windows.

## Notation across the calculations

The letter $s$ denotes different local scales in each proof. In ENDPOINT.md it is distance in units of the tagged nearest distance. TRIPLES.md normalizes by the shortest edge. PARTNERS.md normalizes by the middle edge. The vertex multiplier is
$$
m_d=\tfrac12\mathbb E^0 r_0=\Gamma(1+1/d)/(2v^{1/d}),
$$
where $v$ is unit ball volume. This follows by integrating the void probability $\exp(-vR^d)$. It equals $1/4$ in dimension two. The two triple calculations already give absolute contributions per point and receive no extra factor $m_d$.
