# Can the same matching pay all the charges?

**Johannes Gast · Mathematical supplement · Unrefereed**

A perfect matching has to leave every odd group of points at least once. The difficulty is that one edge can leave several such groups at once. Think of its length as a line segment. We first reserve room at each end for a point and its triple. Larger groups can then use disjoint intervals of the remaining segment. This proves the sum for every matching before any probabilities enter.

The starting points are [Edmonds's odd-set inequalities](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn1-2p125_A1b.pdf), Nakul Tiruviluamala's capped prices and single-linkage triples [in the plane](https://github.com/teorth/optimizationproblems/pull/1668) and [in space](https://github.com/teorth/optimizationproblems/pull/1669), [Gast v2](https://github.com/jg-codes/random-euclidean-matching/tree/1c5c59bf62e9f159b5d1e90e9112a058f1616f49/v2) and [Manan Gupta's planar ordered proof](https://github.com/mnn31/random-euclidean-constants-3d/tree/0b5d5a5e5a6b49f776e5ce26a05ce1dcad355a47/matching/planar_ordered). Section references to Gupta are to PROOF.md at this revision. The spatial cosine refinement in [§5](triple/SPACE.md) builds on [Anonymous, #1800, §2](https://github.com/teorth/optimizationproblems/pull/1800). The additional conditional estimates below retain the assumptions of these source calculations.

## 1. Prices that protect the third point

Take an even set of at least four sites with metric distances $D_{ij}$ all distinct. Write $h_i$ for the nearest distance. Use $(a,c)=(17/20,3/4)$ in dimension two or $(3/4,33/50)$ in dimension three. The ordinary test and price are
$$
 O_{ij}=\tfrac12(a h_i+D_{ij}-a h_j),\qquad y_i=\min(c h_i,\min_{j\ne i}O_{ij}).
$$
For each mutual nearest pair choose its closest outsider $z$ and label the endpoints so that
$$
 r=D_{xy}<L=D_{xz}<L'=D_{yz},\qquad
 Z=\min_{q\notin T}D_{zq},\qquad T=\{x,y,z\}.
$$
Put
$$
 Y=\min(cL,((1+a)L-ar)/2),\quad
 \sigma=L-r/2-Y,\quad \sigma'=L'-r/2-Y.
$$
Here $L<2Y\le2L-r$. A triple is active when $Z\ge2Y$. In that case $h_z=L$ and $T$ is a whole component of the graph of edges of length at most $L$. These components are nested or disjoint as the cutoff grows, so different active triples are disjoint.

Start with $T_{ij}=O_{ij}$. Change it only toward an endpoint $j$ of a mutual pair, from a tester $i$ outside that pair, if $Z<2L-r$. Use $D_{ij}-r/2$ except in the following case. **In the plane, for an active triple and $i\ne z$,** use
$$
 T_{ij}=\max\{O_{ij},\min(D_{ij}-r/2,D_{iz}-Z/2)\}.                     \tag{1}
$$
This last test reserves half the nearest exit at $z$ whenever it raises the ordinary value. All first tests in these cases lie between $O_{ij}$ and $D_{ij}-r/2$ since $a h_i+(1-a)r\le D_{ij}$.

Mark $ij$ if either endpoint names the other as nearest. Let $F_i$ be the minimum of $c h_i$ and the first tests from $i$ on marked edges. Keep marked tests unchanged and on every unmarked edge replace $T_{ij}$ by
$$
 \max(T_{ij},\min(D_{ij}/2,D_{ij}-F_j)).
$$
The final price $p_i$ is the minimum over these final tests and $c h_i$. We have $y_i\le p_i\le F_i$ and mutual endpoints keep price $r/2$ by the mate test and $O_{ij}\ge h_i/2$. Every edge pays its two prices, so $p_i+p_j\le D_{ij}$. A strict increase on an unmarked edge reserves $F_j\ge p_j$ at the other end. A first increase leaves $r/2$ at a mutual endpoint. Otherwise the ordinary tests sum to the edge length.

Credit $u_i=p_i$ except at an active third point, where credit
$$
 u_z=\min(Y,p_z)+[p_z-Z/2]_+ .
$$
This is the compensation of [v2 STRIP](../v2/source/STRIP.md). In particular $u_z\ge y_z$ since $y_z\le Y$.

## 2. A single formula for the triple

For each active $T$, $i\in T$, $q\notin T$, put
$$
 B_i(q)=
 \begin{cases}
 \min(c h_q,\min_{j\in T}O_{qj}) & (d=2),\\
 \min(c h_q,O_{qi}) & (d=3),
 \end{cases}
 \qquad R_i(q)=\min(D_{iq}/2,D_{iq}-B_i(q)).
$$
Choose any $s\ge0$ at most
$$
 \left[\min_{q\notin T}\min\{R_z(q)-Y,\ R_x(q)-r/2+\sigma',\
 R_y(q)-r/2+\sigma\}\right]_+.                                      \tag{2}
$$
In the plane this maximum is exactly Gupta's $\zeta_T$ in §7A.1. Inactive clusters have zero charge by the test at $z$. In space, every positive physical layer certified by v2 LONG_EDGE §§1–3 satisfies (2) by its three exit requirements. The measure of certified layers is at most their supremum. No assumption on gaps is needed.

Write $w=\min(Y,p_z)$. Then $w+s\le Y+s\le Z/2$. If $p_z>w+s$, use $p_z$ in full and omit this triple from the following construction. Indeed $p_z\ge u_z+s$, whether $p_z\le Z/2$ or $p_z>Z/2$. In each retained triple let
$$
 \delta_x=[s-\sigma']_+,\quad \delta_y=[s-\sigma]_+,\qquad
 \alpha_x=r/2+\delta_x,\quad \alpha_y=r/2+\delta_y,\quad \alpha_z=w+s.
$$
Elsewhere set $\alpha_i=p_i$. We claim that every edge from a retained triple to an outside point $q$ satisfies
$$
 \alpha_i\le\min(D_{iq}/2,D_{iq}-p_q).                              \tag{3}
$$
The case $s=0$ follows from price feasibility, $p_z\le Y\le Z/2$ on a retained triple and $r\le D_{iq}$. For $s>0$ the half bound comes from (2) or the base $r/2$. The base is always paid by price feasibility. Only $p_q>B_i(q)$ needs discussion.

* In space an ordinary first test towards $i$ requires a strict final increase, hence $p_q\le D_{iq}/2$. A changed first test must be towards a pair endpoint and forces $Z<2L-r$, hence $s<\sigma$. Both endpoints have their base prices.
* In the plane the cap cannot minimize. Choose $j\in T$ minimizing $O_{qj}$. If $p_q>T_{qj}$ then $p_q\le D_{jq}/2$ by a strict final increase, and $D_{jq}-D_{iq}\le a(h_j-h_i)$ by minimality. If $h_j\le h_i$, use the half bound at $i$. Otherwise $j=z$ and $i$ is a pair endpoint. Then
$$
 D_{iq}-p_q\ge D_{zq}/2-a(L-r)\ge Y+s-a(L-r)
 \ge r/2+s-\sigma .
$$
  This and the base pay either endpoint. In the remaining case $O_{qj}<p_q\le T_{qj}$, necessarily (1) applies. It gives $s<\sigma$ and $D_{qz}-p_q\ge Z/2\ge Y+s$, proving (3).

Gupta's three cases in Lemma 7A.2 can now be written with one odd-set price
$$
 b_T=(\delta_x+\delta_y)/2,\qquad \pi_i=\alpha_i-b_T\quad(i\in T).
$$
Elsewhere take $\pi_i=p_i$. Nonnegativity follows from $\delta_y-\delta_x\le L'-L\le r$ and $b_T\le s$. Internal edges satisfy
$$
 \pi_x+\pi_y=r,\quad \pi_x+\pi_z=r/2+w+s-\delta_y\le L,\quad
 \pi_y+\pi_z=r/2+w+s-\delta_x\le L'.
$$
On an exit, point and odd-set price together cost $\alpha_i$. Equation (3) pays this with the opposite price. If both endpoints belong to different retained triples each uses at most half the edge. For a retained triple $\sum_{i\in T}\pi_i+b_T=r+w+s=\sum_{i\in T}u_i+s$. Every odd set has a crossing edge in every perfect matching. Summing proves the lower bound $\sum_i u_i+\sum_T s$.

### Why reserve the third point?

![The four-point example and the balance on the long edge.](figures/guard.svg)

Take $x=(0,0)$, $y=(-200,0)$, $z=(250,0)$, $q=(t,\sqrt{253^2-t^2})$ with $t=(253^2+250^2-299^2)/500$. The lengths $D_{xq},D_{zq}$ are $253,299$ and $365<D_{yq}<366$. That last test never binds. Here $2Y=292.5<Z=299<300=2L-r$ and $s=3.25$. Unrestricted first replacements give prices $(4000,4000,5929,6031)/40$. Clipping the third price to $5850/40$ and adding $s$ would demand $20011/40$, above the optimum $499$. Equation (1) caps the price at $q$ at $299/2$ and the resulting sum equals $499$. [The integer check](checks/guard_check.py) evaluates both choices.


## 3. Larger odd components can spend the remaining intervals

At each $t>0$ join distances at most $2t$. For each component $S$ of size $5,7,9$ count the length of the set of times when
$$
 c h_i\le t,\quad r_3(i)\le 2t\quad (i\in S),\qquad
 D_{ij}-c h_j\ge t\quad (i\in S,\ j\notin S),                         \tag{4}
$$
where $r_3$ denotes third-nearest distance. This length can be added as another odd-set price.

Indeed $S$ cannot split a retained triple by nesting. For an inside vertex outside those triples we have $\alpha_i=p_i\le t$. On an inside triple all demands are at most $Y+s\le Z/2\le r_3(z)/2\le t$, since $z$ has at most two other sites closer than $Z$. The outside endpoint $j$ on a crossing edge either costs $\alpha_j\le c h_j$ or, by (3), costs at most $D_{ij}/2$. Thus the times charged on side $i$ lie inside
$$
 [\alpha_i,\min(D_{ij}/2,D_{ij}-\alpha_j)].
$$
They are disjoint up to endpoints for different components by uniqueness at each $t$. Reflect the charges at $j$ in the other half of the segment. This leaves both old costs intact and proves the full inequality. The same proof works for arbitrary odd sizes at least five.

For a component estimate by tagged stars, at fixed $t$ let $m$ count sites in $S$ within $t/c$ of all its members. A qualifying tag must be one of those $m$. All external sites are farther than $2t\ge t/c$, so it has a unique such set of $|S|-1$ nearest neighbors. Giving each qualifying tag weight $1/m$ spends at most one copy of (4). In particular one may combine the disjoint sizes and times in the component integral. The [component calculation](components/README.md) implements this rule. The simpler empty-annulus calculation is an alternative lower estimate on those same times.

## 4. Which vertex and pair estimates survive?

Use v2 [ENDPOINT](../v2/source/ENDPOINT.md), [CUT_MOMENTS](../v2/source/CUT_MOMENTS.md), [CUT3](../v2/source/CUT3.md), [REFINEMENT](../v2/source/REFINEMENT.md) and [TILTED](../v2/source/TILTED.md) for the ordinary price $y_i$. Use the last spatial repeat iteration once. In TILTED §5 the update $D_{j+1}=L(D_j)$ starts at zero and $L$ is nonnegative, nondecreasing and bounded by $F_*$ throughout the cell. Induction gives $D_j\le D_{j+1}\le F_*(D_j)\le Q-1$ and hence $D_{j+1}\le F_*(D_{j+1})$. The third update is another admissible replacement for the same term.

For the additional pair events of v2 [SPATIAL](../v2/source/SPATIAL.md), [PLANAR](../v2/source/PLANAR.md) and [STRIP](../v2/source/STRIP.md) normalize the tag's nearest distance to one and call its nearest point $e$. The target layer is $(1+\xi)/2$ for $0<\xi<2c-1$. Put $b=1-\xi/a$. An ordinary test at distance $D$ toward a point of nearest distance $h$ passes exactly when $h\le b+(D-1)/a$. All changed first tests dominate the ordinary ones. Some unmarked tests depend on other first tests through $F$, so one must check each event.

**Event 0.** The tag passes the ordinary test toward $e$. Its nearest ordinary failure $v$ names $w$ at distance $r_0$. For the near case put $d_0=D_{0v}<1+\xi$ and let $\mu(p)$ be the distance to the nearer of $v,w$. The mutual pair has $r_0>b+(d_0-1)/a>b$. Its nearest outsider has $L\le d_0$. If that outsider is the tag, $e$ is within $1<L$. If it is $e$, the required residual witness is within $b<L$. Every other possible first outsider $p$ has $\mu(p)=L<d_0$. The shell rule requires a neighbor outside the pair within $\min(b+(D_{0p}-1)/a,\mu(p))$, even beyond the ordinary test range. Thus $Z\le L<2Y$ in all three cases. This is the near rule in SPATIAL, retained by PLANAR §“Finite feasibility, counting and locality”. In the far case $F_v\le r_0-h_w/2$ and $F_w\le r_0/2$ still follow from the marked edge. Even when $w$ has a different mutual mate, a replacement toward $w$ respects the first bound. A replacement toward $v$ from $w$ cannot occur since $v$ could be mutual only with $w$. These are exactly the far-case bounds needed by the two unmarked tag edges. If the tag itself is an active third point, ordinary success toward $e$ and the cap bound the credited layer by $Y$.

**Event 1.** The tag fails the ordinary test toward $e$. The mutual pair $e,w$ has $b<r<1-\xi$ and a first outsider $z$ distinct from the tag at $r<L<1$. The tag is called $q$ here. Both endpoints are at distance at least one, so $D_{qj}-r/2\ge(1+\xi)/2$ for both. In space the usual companion condition $Z<2L-r$ suffices. Thus the enlarged direction range $|w|\ge1$ about the tag is valid there too.

In the plane use the lower endpoints $l\le L$, $1+y\le D_{qz}$ and upper endpoints $R\ge r$, $X\ge\xi$ of the event-1 construction. For the largest search radius take
$$
 K_0=\max(l,\min(2l-R,7l/5)),\qquad
 K=
 \begin{cases}
 K_0 & y\ge X,\\
 \max(l,\min(K_0,\max((1+a)l-aR,\ 1+2y-X))) & y<X.
 \end{cases}                                                       \tag{5}
$$
A residual companion within $K$ gives $Z\le K$. If $Z\le l$ the pair is inactive. Otherwise $Z\le2l-R\le2L-r$ and $Z\le7l/5<2cL$. Boundary equalities at the actual thresholds have probability zero. If $Z\le(1+a)l-aR$ the pair is again inactive up to equality. In the remaining cases $y\ge X$ gives $D_{qz}-Z/2\ge D_{qz}/2\ge(1+\xi)/2$, by $Z\le D_{qz}$. For $y<X$ we have $Z\le1+2y-X$, so $D_{qz}-Z/2\ge(1+X)/2$. This proves both tests under (1). The first search remains at most $l$ and the other searches at most $7l/5$ as in SPATIAL, §“Event 1” under “Direction integrals and witness volumes”. At each higher orientation level every earlier estimate still applies. Running maxima therefore remain valid. The code rounds $y$ down and takes the second branch on an uncertain comparison.

**Event 2 and strip.** The tag is $z$ for the pair $e,w$, with the same range of $r$ and $L=1$. Here $2Y=1+a(1-r)<1+\xi<2-r$. Event 2 requires $Z<2Y$, while the strip requires $2Y\le Z<1+\xi$. Both have the full first replacement at $z$ towards both endpoints. In the strip the layer above $Z/2$ is paid by $[p_z-Z/2]_+$. The cap at $Y$ and this surplus pay disjoint intervals.

In events 1, 2 and the strip, $e$ determines $w$ even if $w$ also fails an ordinary test. The first outsider and the next point at $Z$ are unique. These events and event 0 are disjoint at the given tag and layer. The enlarged spatial direction range in events 1 and 2 includes the old angular BAND. Retain the strip once and discard BAND. The tagged ordinary price, the disjoint extra layers and the odd sets require no mutual independence.

## 5. Integrating a complete spatial triple payment

To compare (2) with the [calculation in space](triple/SPACE.md), take $L=1$, $r=\rho$, $L'=1+\Delta$ and use $t>0$ for one proposed layer in those units. Write $m=\rho/2+[t-\sigma]_+$. The three exit requirements for every outsider $p$ are
$$
 R_x(p)\ge\max(\rho/2,m-\Delta),\qquad R_y(p)\ge m,\qquad R_z(p)\ge Y+t .
$$
Indeed, for a required amount $u$ at $i$, write $D=D_{ip}$. We need $D\ge2u$ and either $c h_p\le D-u$ or $a h_p\le D-2u+a h_i$. These are exactly the half-distance and witness tests of the sweep. Beyond its outer radius, $h_p\le D$ suffices. For a point set free at $x$ use $R_x(p)\ge\max((1-c)D,((1-a)D+a\rho)/2)$ and the reduced threshold there. Since $\sigma'=\sigma+\Delta$, the three inequalities give (2) directly with $s=t$. Rescaling restores physical lengths.

The [calculation in space](triple/SPACE.md) retains the longer side in the triple and divides the integral into four disjoint intervals. In particular use (1) of that calculation with the sharper lens volume of its §4. That is also the probability estimate in [CONTACTS](CONTACTS.md), equation (4), after a change of units. If the middle side has length $R$, the first calculation rescales distances by $1/R$, and the second by $u_*/R$. Multiply the latter normalized volumes by $u_*^{-3}$ to get back to the former. The intensity changes inversely, so every void exponent is unchanged.

## 6. Transfer to the limit and use of contacts

Scale the sample to a cube of volume $n$. Use the even subsequence, the standard limit in mean as in v2 DUAL, and length per site with each edge counted once. For bounded nearest distance, the cap restricts relevant tests to $D\le (2c-a)h_i/(1-a)$ by the ordinary lower bound. On a test toward a mutual endpoint the tester bounds the first outsider distance. Searching to $2L$ from the third point suffices to decide every first replacement. For an unmarked increase the opposite marked minimum is local by the same argument. An active third with bounded nearest distance has $L=h_z$ and detecting a positive surplus requires no search beyond $2cL$ for $Z$.

Truncate the triple and larger-component calculations separately at bounded shape, anchor and layer ranges. Only fixed windows are needed there by the explicit outer radii and witness radii. For (4) in the tagged-star calculation restrict the distance to the chosen neighbor first. For fixed truncations, interior tagged samples converge on these windows by convergence of counts and identical conditional position laws. The discarded boundary fraction tends to zero. Each triple has one anchor where the two shorter sides meet. The ordered insertion factors tend to one. Remove the truncations by monotone convergence of the nonnegative scores. Standard sources for the limit and Palm identities are Steele (1981), Yukich (1998) and Last–Penrose (2017), as cited in v2.

Only vertex and pair layer probabilities use $m_d=\Gamma(1+1/d)/(2v^{1/d})$, with $v$ the volume of the unit ball. The triple, contact and larger component integrals are already in length per site.

In the plane take Gupta's $J+K$ once, by §§7A.1 and 7B.3, Theorem 7B.5. Program 1 column d can mix the ordered and first-moment bounds (§§9A.1, 9B.1 and 10), so use CONTACTS (6), protecting their maximum pointwise. Program 2 uses the ordered estimate with the weaker void fallback (§9B.2), so CONTACTS (5) suffices. The two planar rows in [Evidence](EVIDENCE.md) are alternatives. In space use [the integral of §5](triple/SPACE.md) as the whole old triple payment and apply CONTACTS (5) once, targeting the deletion estimate with the sharper lens cost. The contact inequalities hold before splitting intensity or averaging over shapes, so their additional integrals can use separate meshes. No older triple integral, longest-edge increment or smaller contact calculation is added again.
