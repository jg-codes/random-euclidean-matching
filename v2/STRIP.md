# A compensated increase for the third vertex

Additional contribution for 113a and 113b. The old vertex, pair and triple lower sums can be retained with the provisos below. The new strip contributes one additional nonnegative integral. The numerical floors depend on the indicated local proofs and are unrefereed.

| Dimension | a | c | Extra layer floor | Extra cost per point, floored |
|---|---:|---:|---:|---:|
| 2 | 0.85 | 0.75 | 0.00001713937564918 | 0.00000428484391229 |
| 3 | 0.75 | 0.66 | 0.00002613858699358 | 0.00000723986946351 |

The failure that suggested this change occurs at coordinates 0, 9, 24, 44, 60, 71 on a line with the 3D parameters. Simply removing the exception for the third vertex can give a price sum of 40 plus an old sweep credit of 0.125. The exact matching optimum is 40. We keep the old credit only by paying for it out of an increase at that third vertex.

## Finite accounting

Use the notation of SPATIAL.md in either dimension. All distances in this section are physical. A mutual pair has length $r$, its first outsider $z$ is at distance $L$ from the pair, and $Z$ is the distance from $z$ to the nearest point outside the three. Put
$$
Y=\min(cL,((1+a)L-ar)/2),\qquad \sigma=L-r/2-Y.
$$
The triple is active for $Z\ge 2Y$. Distances are distinct, as holds almost surely, and there are at least four points. Active triples are disjoint by single linkage.

Change the first test towards either endpoint of this pair for **any** tester outside the pair, including $z$, whenever $Z<2L-r$. The replacement is $D-r/2$ on an edge of length $D$. This subsumes the old inactive-pair rule since $2Y\le 2L-r$. All other first tests are $O_{uv}=(a r_u+D-a r_v)/2$ for the tester $u$ and target $v$. As in SPATIAL.md, mark an edge when at least one endpoint names the other as nearest. Compute $F_v$ from the cap and the new first tests from $v$ on marked edges. On unmarked edges take the maximum of the first test and $\min(D/2,D-F_v)$. Write $p_u$ for the minimum of the cap and all final tests from $u$.

Every price dominates the ordinary price. Both mutual endpoints retain price $r/2$. Every edge pays its two prices. A strict second increase leaves at least $F_v$ on the opposite side, a first replacement leaves $r/2$, and the two ordinary tests add to $D$. In particular $p_u\le F_u$ since marked edges keep their first tests.

Let $T$ be the length of the set of positive layers certified by the triple sweep of TRIANGLE.md in physical units. The following three properties suffice.

1. For a certified layer $t$, each crossing edge at vertex $i$ has $D/2\ge m_i$ and $D-\min(c r_q,O_{qi})\ge m_i$, where $q$ is its outside endpoint.
2. The third vertex requires $m_z=Y+t$. Thus $T\le[Z/2-Y]_+$ and only active triples can contribute.
3. At the two pair vertices $m_i\le r/2+[t-\sigma]_+$. The guard requirements must still suffice for the deterministic triple charge. The asymmetric refinement also works if a reduced requirement uses the extra internal slack available when that particular vertex exits alone.

At every active third vertex use the accounted amount
$$
a_z=\min(Y,p_z)+[p_z-Z/2]_+ .
$$
Use $a_u=p_u$ elsewhere. Then every perfect matching has length at least $\sum_u a_u+\sum T$.

To prove this, first drop the triples with $p_z>Z/2$ from the deterministic triple argument. Their credit is already paid because $a_z+T\le p_z$. Use the full price $p_z$ as the edge payment at these vertices. At each remaining active third vertex clip the price to $\min(Y,p_z)$ to respect the internal slack. This cannot increase any edge payment.

For each remaining triple the guard for any outside point $q$ holds even when $q$ is the third vertex of a dropped triple. If its test toward $i$ first stayed ordinary, either $p_q\le\min(c r_q,O_{qi})$ or a strict second increase implies $p_q\le D/2$. If the first test was replaced, $i$ must be a shortest-pair endpoint of this very triple. In that case $Z<2L-r=2(Y+\sigma)$ forces $t<\sigma$ and $m_i\le r/2$. A first replacement gives $p_q\le D-r/2$ and a strict second increase would also suffice. The original edge and internal-slack accounting therefore pays every certified layer. The guard lower bound on the deterministic credit holds for every such $t$, so it also holds for their total length, even without assuming that they form an interval.

The original ordinary prices remain covered, since their value at $z$ is at most $Y$. The original pair events of PAIRS.md or SPATIAL.md remain covered as well. In far event 0 the marked-edge bounds $F_v\le r-r_w/2$ and $F_w\le r/2$ still follow from the pair's marked edge. The other events use only retained first replacements. If the tag itself is an active third vertex, then its nearest point $e$ is in that active pair. Event 0 includes ordinary success of $e$, which bounds the credited layer by $Y$. Event 1 requires a different first outsider to the pair and old event 2 requires inactivity. Neither can occur at such a tag. This reasoning also allows relaxing $|w|\ge1+a(r-b)$ to $|w|\ge1$ in events 1 and 2 whenever the two first replacements apply.

## The new layers

Normalize the tagged nearest distance to one and call its nearest point $e$. For $0<x<B=2c-1$ write $b=1-x/a$, $h_t=b+(t-1)/a$. Insert $w$ at distance $r$ from $e$ and $q$ at radius $U$ about the tag, with
$$
 b<r<1-x,\qquad |w|\ge1,\qquad
 1+a(1-r)<U<1+x,\qquad \min(|q-e|,|q-w|)\ge1 .
$$
Require the residual process to avoid the radius-$U$ ball at the origin and the two unit balls at $e,w$. Require an outside companion for $q$ within $h_U\le1$, and require all remaining residual points to pass their ordinary tests. The companion passes its own test because its radius is at least $U$. The point $w$ is a fixed insertion and need not be outside the radius-$U$ ball.

Now $e,w$ are mutual and the tag is their first outsider. Here $L=1$, $2Y=1+a(1-r)<1+x<2c$, $Z=U$, and $Z<1+x<2-r$. The ordinary test toward $e$ fails. Both first replacements pay the layer $(1+x)/2$ since $r<1-x$ and both target radii are at least one. All other tests pass, so $p_z\ge(1+x)/2>U/2$. This layer is covered by the surplus $[p_z-U/2]_+$, in addition to the earlier layers at most $Y$. The pair, first outsider and closest point outside the triple are unique. The event is disjoint from all earlier events, in particular from old event 2 with $U<2Y$.

The truncated Palm argument of DUAL.md applies. At fixed nearest-distance cutoff, the pair and this strip use bounded neighborhoods because $r<1$, $U\le1+B$ and ordinary obligations have radii below $1+B/(1-a)$ in normalized units. For first tests on bounded edges, the outside tester bounds $L$ and the new comparison needs a search only to $2L$. An active third vertex with bounded nearest distance has $L$ equal to that distance. To decide its surplus, searches beyond $2cL$ are unnecessary because $p_z\le cL$. Truncate the original triple score separately, take the interior limit first, then remove the cutoffs by monotone convergence of nonnegative contributions. This uses the same matching limit as the old proof.

## Integration and checks

Use the witness, competitor and directional bounds for event 2 in PAIRS.md in **both** dimensions. These bounds require $h_U\le1$, $|w|\ge1$ and the indicated void, all true here. The retained direction of $w$ uses threshold $D=1$. At this value the polar cosine cutoff is $r/2$, increasing in the pair length. Score the three-dimensional strip with the same conservative event-2 geometry, separately from any C++ evaluation of the old events.

Set $0<z<1-a$, $0<\eta<1$, and
$$
U=1+x(1-z),\qquad r=1-\frac{x}{a}(1-z-\eta(1-a-z)).
$$
The strip is covered exactly once. For fixed $x$, the absolute Jacobian is $x^2(1-a-z)/a$. The existing radial density adds $(d+1)(2d+1)U^{d-1}r^{d-1}$. On an $x,z,\eta$ box, $U$ increases with $x$ and decreases with $z$. The pair length decreases with $x$ and increases with $z$ and $\eta$. Use the lower $U$ and integrate the affine lower interpolation in $\eta$ raised to power $d-1$ exactly. The Jacobian integrates independently over $x,z$. The remaining score uses upper void radii, lower guard thresholds and the original angular bounds. The gamma factor, direction measures, sweep, Jensen step and running maxima are unchanged from PAIRS.md. See the SHA-256 pin in strip.py.

From this directory, with Python and python-flint 0.9.0, substitute the unpacked base directory as needed.

~~~sh
python3 -B strip.py .
python3 -B strip_float.py
python3 -B geometry.py
~~~

Compare the first output directly with strip.log. The second program reads that file and separately implements the cell formulas in binary floating point. This checks transcription and weighting only. The third is a separate exact finite audit. Neither replaces an independent directed reproduction or review of the analytic assumptions. The per-point conversion uses $m_2=1/4$ and the existing lower bound $m_3>0.27698013918254510235$. Treat the table as additional floors, never as replacements for the original pair rows.
