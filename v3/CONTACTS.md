# Two witnesses for one matching bound

*A common probability estimate for planar and spatial random Euclidean matching*

Take three fixed sites in a random cloud. A test at another site asks whether it has a neighbor inside a prescribed ball. Two small pictures explain where the old probability estimates lose information.

* **Close neighbors.** The site $p$ has passed its test. A later site $q$ can use $p$, even if $p$ could never use $q$. Keep $p$ in view after its test.
* **Separated neighbors.** Two sites have failed. A first-moment bound subtracts the probability of this outcome twice. Recover one copy by giving the second failure a predecessor.

![The two tests at the same sites before and after the rotation.](figures/witnesses.svg)

These are tests of a possible payment to a triple. A site may witness many tests. A matching still uses each endpoint at most once.

For a concrete example use $z=(0,0),x=(2/3,0),y=(2/3,1/2)$ and $p=(-1.05,0)$ in the units of §2. Put $q=(-28/29,-147/145)$ on the circle of radius $1.4$ about $z$. In the plane the search radii are $11/15$ and $6/5$. Their distance is about $1.017$, so $q$ can use $p$ but $p$ cannot use $q$. A third point at $(-1.65,0.30)$ passes the test at $p$ while staying out of reach of $q$. Now remove the third point and rotate $q$ to $(-49/125,-168/125)$ on that same circle. Their distance is about $1.496$ and both fail if the two search disks contain no other sites. The same picture works in a flat slice through space with search radii $5/6$ and $15/11$.

### What changes

In [Manan Gupta's planar argument](https://github.com/mnn31/random-euclidean-constants-3d/tree/0b5d5a5e5a6b49f776e5ce26a05ce1dcad355a47/matching/planar_ordered), two programs bound the same triple payment. One can switch between two probability estimates. The other uses the ordered estimate. In space the ordered estimate also admits a saving for the longest side. The table gives **alternative increments** on the grid in §9, in expected matching length per point at intensity one.

| Starting triple calculation | Required comparison | Increment, rounded down |
|---|---|---:|
| Plane, Gupta program 1 column d | Both probability estimates | $0.00015084232103495$ |
| Plane, Gupta program 2 | Ordered only | $0.00017664113255368$ |
| Space, ordered sweep with the long-edge saving | Ordered only | $0.00004672329682254$ |

Each increment assumes a compatible proof of the corresponding old payment and of its numerical lower sum. Use **one** row. It replaces any previous correction for earlier or reciprocal witnesses. In particular the first two rows are two ways to continue the planar calculation.

The geometric inputs come from [Johannes Gast's ordered Poisson argument, v2](https://github.com/jg-codes/random-euclidean-matching/tree/1c5c59bf62e9f159b5d1e90e9112a058f1616f49/v2), especially ORDER, TRIANGLE, STRIP and LONG_EDGE, and [Gupta, §§7A–7B, 9A–9B and 10](https://github.com/mnn31/random-euclidean-constants-3d/blob/0b5d5a5e5a6b49f776e5ce26a05ce1dcad355a47/matching/planar_ordered/PROOF.md). Their antecedents include L. Eriksson's vertex and odd-cut arguments, Z.-N. Ye's isolated triples and N. Tiruviluamala's single-linkage triples and caps. The present argument keeps their matching payment rules fixed. It changes the lower estimate of a probability inside the triple integral. Its derivation and computational checks used AI tools. The result is computer-assisted and unrefereed.

Sections 1–3 prove the probability comparison. Section 4 fixes the units and boxes. Sections 5–7 supply explicit geometric bounds for the integrals. Section 8 explains the last averaging step, where one must protect the method that switches between estimates. Section 9 retains higher powers of the same gain.

## 1. Keep the sites that have already passed

In a finite window with diffuse Poisson intensity measure $\mu$, let the disjoint regions $C,D,F$ be the core, test sites and free sites. The core must be empty. Every occupied $p\in D$ needs some *other* occupied site in a fixed measurable neighborhood $N_p$. A real rank orders $D$ with ties of zero measure. Put
$$
 W_p=(N_p\cap F)\cup\{q\in D:q>p,\ q\in N_p,\ p\in N_q\},
 \qquad L_p=\{q\in D:q<p,\ q\in N_p\}.
$$
The inequality $q>p$ compares ranks. We may shrink either set. Write $z_p=e^{-\mu(W_p)}$, $a_p=1-z_p$. Then
$$
 \boxed{\quad
 P(\text{success})\ge
 \exp\left(-\mu(C)-\int_D z_q e^{-J_q}\,d\mu(q)\right),
 \quad J_q=\int_{L_q}a_p\,d\mu(p).
 \quad} \tag{1}
$$
Setting every $J_q$ to zero gives the old ordered bound.

**Proof.** Pay the independent core void first. Expose the first occupied test site $p$, even if an earlier site has already served it. Remove every later obligation that $p$ can serve. If $p$ still needs help, require a point in $W_p$. Every location there is now free of obligations, so inserting there can only help the residual event. Its conditional probability when $W_p$ is empty is at most its unconditional probability. Requiring occupancy therefore costs at most a factor $a_p$.

More explicitly, let $P(S,A)$ be the residual probability when the suffix $S$ remains to be sampled, with obligations on $A\subseteq S$. Put $S_p=\{q\in S:q>p\}$ and $A_p=\{q\in A\cap S_p:p\notin N_q\}$. Poisson insertion at the first occupied site gives
$$
 P(S,A)\ge e^{-\mu(S)}+\int_S e^{-\mu(S\setminus S_p)}
       (1-z_p\mathbf1_{\{p\in A\}})P(S_p,A_p)\,d\mu(p).
$$
Iterate over the full suffix and discard the nonnegative remainder. The void factors telescope. Summing the terms for all finite ordered configurations gives
$$
 P(D,D)\ge \mathbb E\prod_{q\in\Pi:\ \Pi(L_q)=0}a_q
$$
for a fresh Poisson process $\Pi$ on $D$. Independently color its points green with probability $a_q$ and red otherwise. The product is the conditional probability that each red point has an earlier companion. It suffices that each has an earlier **green** companion. Conditional on the green process $G$, the forbidden red sites have mass $\int_D z_q\mathbf1_{\{G(L_q)=0\}}\,d\mu(q)$. Apply Jensen to the exponential of its negative, then use the green void formula. This proves (1). The independent colors belong to this calculation alone. If a smaller earlier set was chosen, requiring the corresponding earlier green witness is again sufficient.

## 2. Three fixed sites and two old estimates

Let $d=2$ or $3$, let $v$ be the unit ball volume, and let
$$
 (a,c)=(17/20,3/4)\quad\text{or}\quad(3/4,33/50)
$$
respectively. The physical side lengths in increasing order are $\rho R,R,DR$ with $0<\rho<1<D$. Label the sites so $xy$ is shortest and $yz$ longest. At payment layer $tR$, $t>0$, set
$$
 Y=\min(c,(1+a-a\rho)/2),\qquad u_*=[2(Y+t)]^{-1}.
$$
Rescale distances by $u_*/R$ and divide volumes by $v$. Now $|xy|=\rho u_*, |xz|=u_*, |yz|=D u_*$. A ball of radius $s$ has volume $s^d$ and the intensity in these units is $\lambda=v(R/u_*)^d$. Use $D_i$ for distance to center $i$ and $r_i=(\rho u_*,\rho u_*,u_*)_i$ for its nearest anchor distance.

### A reference sweep in both dimensions

Define radii
$$
\begin{aligned}
 P_z&=1,\quad P_x=P_y=\max(\rho u_*,1-2(1-\rho)u_*),\quad F_i=P_i-ar_i,\\
 C_i&=\max(u_*,P_i),\quad B_i=\max(C_i,\min(P_i/(2-2c),F_i/(1-a))),\\
 A_i(k)&=\min(B_i,\max(C_i,\min(P_i/2+ck,F_i+ak))).
\end{aligned}
$$
Use $C,B,A(k)$ for unions of the corresponding three balls, $X=A_x=A_y$, $Z=A_z$. The sweep starts at $C$ and ends at $B$. Each location $p\in B\setminus C$ has rank equal to its first entry level
$$
 k(p)=\min_{i:D_i<B_i}\max((D_i-P_i/2)/c,(D_i-F_i)/a).
$$
It needs a neighbor within $k(p)$. Later tests automatically return the favor whenever they serve this one. Take $W_p=B(p,k(p))\setminus A(k(p))$, where $B(p,r)$ denotes a ball. The old ordered estimate is
$$
 Q=e^{-\lambda\Psi},\qquad
 \Psi=|C|+\int_{B\setminus C}e^{-\lambda |W_p|}\,dp . \tag{2}
$$

### Which event receives the gain?

**Plane.** Gupta's true thresholds after rescaling are
$$
 (m'_x,m'_y,m'_z)=(1/2+\rho u_*-D u_*,\ 1/2+\rho u_*-u_*,\ 1/2).
$$
His core $C'$ has radii $\max(u_*,2m'_i)$. Outside it define
$$
 g=\min_i(D_i-m'_i),\quad H=\min_i(D_i-ar_i),\quad
 k'=\max(g/c,(2g-H)/a).
$$
The actual test region has $k'<\min_i D_i$ and its neighborhood is the ball of radius $k'$. These are the tests of Lemmas 7A.4–5. The ordered estimate $L=P_{iii}$ of Lemma 7B.4 omits from that neighborhood the union with radii $\max(u_*,2m'_i,m'_i+ck')$. This union contains the core and all earlier tests. The estimate $P_i$ is no larger than $L$.

Success in the reference sweep suffices for this actual event. Indeed $m'_i\le P_i/2$, so the core requirement holds. If the nearest distance of a site to another point including the anchors is $h$, then $h\le D_i$. For each $i$ it suffices to have
$$
 \min\{ch,(ah+D_i-ar_i)/2\}<D_i-P_i/2 .
$$
Outside $B_i$ this follows from $h\le D_i$ and the definition of $B_i$. Inside it follows by inversion because the reference sweep requires $h<k(p)$. Taking the minimum of the second price over the centers gives Gupta's test. Boundaries are null. The level sets of $k'$ have zero volume by the argument of Lemma 7B.4. The reference ranks have the same property by radial inversion.

The other estimate $F=P_{ii}$ is the core void minus the mean number of failures on that void. If $N$ counts unserved tests, then the actual success probability $P$ satisfies
$$
 P-F=\mathbb E[\mathbf1_{\{C'\ {\rm empty}\}}(N-1)_+]. \tag{3}
$$
The old integral for program 2 is bounded by the integral of $L$, including where it falls back to $P_i$. Program 1 column d may use either estimate on each part. Its target is bounded by the integral of $\max(L,F)$. This follows from §9A.1 and the program descriptions in §9B.1–2. In §10 the totals with columns a and b on identical boxes differ, so it would be unsafe to assume column d used the ordered rule alone.

**Space.** The long-edge rule of Gast, LONG_EDGE §§1–3, makes the following locations free. Write $s=D_x$ and $M(s)=\max((1-c)s,((1-a)s+a\rho u_*)/2)$. The removed set is
$$
 S=\{u_*\le s<B_x,\ D_y\ge X(s),\ D_z\ge Z(s),\
      |yz|\ge u_*+[P_x/2-M(s)]_+\}.
$$
The required void is now $C\setminus S$. Remove $S$ from the tests but retain every old witness at surviving locations. One target for the old lower integral is
$$
 L=\exp\left[-\lambda\left(\Psi-\int_S e^{-\lambda q(p)}dp\right)\right]. \tag{4}
$$
Use $q=0$ on $C$. On $S\setminus C$ the first active center is $x$, since the levels at $y,z$ are at least $s$ and $k=k_x(p)<s$. The witness ball excludes the radius-$s$ ball at $x$. At displacement length $l\le k$ the fraction outside it is $1/2+l/(4s)$. Thus
$$
 |W_p|\le q(p)=k^3\left(\frac12+\frac{3k}{16s}\right)\le \frac{11}{16}k^3 .
$$
The retained ordered estimate dominates (4) with **either** majorant, including the sharper one used by a four-interval integration. Success before the deletion implies success afterwards.

A partition into intervals of the integration variable changes only how the integral of (4) is bounded. For instance, before the final rescaling let $\mu=vR^3$, choose a fixed rate $h>0$ per shape cell and split $h\mu$ at $5/8,5/4,5$. With reference density $f(\mu)=h^2\mu e^{-h\mu}$, each interval $I$ contributes at least
$$
 \Pr_f(I)\exp\mathbb E_{f,\mathrm{angle}}\!
 \left[\log\{\mu^{4/3}L/f(\mu)\}\mid I\right]
$$
by Jensen. The four contributions are disjoint. The conditional angles have the law specified in §4. In these variables a normalized volume in (4) must be divided by $u_*^3$ since $\lambda=\mu/u_*^3$. Any validated lower sum for this integral can be carried forward. The sharpened $q$ above matters when identifying its exact target.

### Two elementary comparisons

Suppose both ordered sweeps admit a common fractional increase $M\ge0$. Since the reference event implies the desired one,
$$
 P\ge(1+M)\max(L,Q)\ge L+MQ. \tag{5}
$$
If the second method also gives $P\ge F+D_0$, then
$$
 P\ge\max(L,F)+\min(MQ,D_0). \tag{6}
$$
These are pointwise inequalities. The new integrals may use different partitions from the old computations. A minimum of two *integrated* gains would generally be too large.


## 3. Two parts of the cloud where the tests agree

Work at the ends $z,y$ of the longest side. In each sector use $s$ for radial distance to its own center.

**At $z$.** Put
$$
 B_z=\min(1/(2-2c),(1-au_*)/(1-a)),\qquad
 k_z(s)=\max((s-1/2)/c,(s-1)/a+u_*).
$$
Take $1<s<B_z$ with $z$ nearest among the anchors.

**At $y$.** Put $\gamma=(1-\rho)u_*$, $P_*=1-2\gamma$, $F_*=P_*-a\rho u_*$ and
$$
 k_y(s)=\max((s-P_*/2)/c,(s-F_*)/a),\qquad
 M_y(s)=\max(1,s+(2-a)\gamma).
$$
Take
$$
 \max(u_*,P_*)<s<\min(P_* /(2-2c),F_* /(1-a)),\quad
 D_x\ge s,\quad D_z\ge M_y(s).
$$
A nonempty interval forces $P_*>\rho u_*$ by the bound on $F_*$. Thus $P_y=P_*$ there. The last condition gives clearance from the larger ball at $z$. Merely being nearest $y$ can give the wrong rank.

Call these regions $T_z,T_y$. They are disjoint up to null sets. In either region the two ranks are exactly the indicated $k_i(s)<s$. In the plane the same center attains both minima defining $k'$. At $y$ the increases in the subtracted quantities on passing to $z$ are $\gamma$ and $a\gamma$, both covered by the clearance. For the reference sweep invert at $k_y(s)$. The smaller radii are $s$. The two unclamped branches of the larger one increase by $\gamma,(2-a)\gamma$, so it is at most $M_y(s)$. At $z$ both radii are at most $s$. The spatial deletion misses both sectors because $s'=D_x<B_x$ implies $Z(s')\ge X(s')\ge s'$ and a point of $S$ would have $D_y,D_z\ge s'$.

The core and earlier tests are contained in the three balls of radii $(s,s,M_i(s))$ where $M_z(s)=s$. For Gupta's rank, take a minimizer $j$ of $g$ at an earlier test. Since $H\le D_j-ar_j$, its distance satisfies
$$
 D_j<\min(m'_j+ck_i(s),\ 2m'_j-ar_j+ak_i(s)).
$$
The same comparison of branches proves the assertion. Use all later and free witnesses in the actual plane, but exclude the radius-$s$ ball at the active center in each of the two sectors. This still includes the witnesses used for $L$ because $m'_i+ck_i(s)\ge s$. In the reference and surviving spatial sweeps the active ball is already excluded.

**The two planar witness sets.** For clarity, write $W_p^L$ for the witnesses used by Gupta in Lemma 7B.4 and $W_p^{+}$ for the choice just made on his actual tests. Outside our two sectors we can keep $W_p^L$. Inside, keep all witnesses outside the core and the earlier tests, excluding also the active radius-$s$ ball. Any later test that witnesses this site has a larger search radius and is served in return. Free sites have no test. Thus these are admissible sets in (1). With $D'$ denoting the actual test region,
$$
 W_p^L\subseteq W_p^+,\qquad
 \exp\!\left[-\lambda\left(|C'|+\int_{D'} e^{-\lambda|W_p^+|}\,dp\right)\right]\ge L.
$$
In the planar application of (7)–(8), use $h_p\le |W_p^+|$ and $V\ge |W_q^+|$ on the actual sweep, and the corresponding bounds on (2) for the reference sweep. Only this inclusion is needed. A lower bound for $|W_p^+|$ need not hold for $|W_p^L|$, since the latter may exclude an extra part of the active ball's surroundings.

### Nearby pairs in the ordered estimate

Fix a later site $q$ and select earlier sites $p$ **in its own sector** that can serve it. Put $V_q=|W_q|$. If $0\le h_p\le |W_p|$, use the mark
$$
 m_\lambda(h_p)=1-e^{-\lambda h_p},\qquad
 J_q=\lambda\int_{\rm selected}m_\lambda(h_p)\,dp .
$$
Enlarging the mark can only help (1), so a smaller mark on each pair is legitimate. In each of the two ordered sweeps (1) gains at least $\lambda\int e^{-\lambda V_q}(1-e^{-J_q})\,dq$ in the logarithm. Use $1-e^{-J}\ge J e^{-J/2}$, equivalent to $2\sinh(J/2)\ge J$. If $G\ge V_q+J_q/(2\lambda)$, equations (2) and (5) with $e^x-1\ge x$ give
$$
 P-L\ge\lambda^2\iint_{\rm near} e^{-\lambda(\Psi+G)}m_\lambda(h_p)\,dp\,dq . \tag{7}
$$
Only one aggregate $J_q$ is used for each $q$. The two sectors add because they have different later sites.

An upper bound $V\ge V_q$, companion radius bound $K$, selected predecessor volume bound $A$ and upper bound $m$ on the chosen marks give
$$
 G=V+\tfrac m2\min(K^d-V,A). \tag{8}
$$
Indeed the predecessor locations are disjoint from $W_q$ inside the same ball. The resulting bound is increasing in $V_q$ for $0\le m\le1$. We use $V$ equal to the volume of a radius-$K$ ball outside the ball of radius $t$ at center distance $t$, where $t$ is the upper radial endpoint and $K/t$ bounds the true ratio. The outside fraction increases with the ratio by dilation of the companion ball to unit size.

### Separated pairs in the first moment

On core vacancy let $N_i$ count failures in each selected sector. Then
$$
 (N_y-1)_++(N_z-1)_+
       +\mathbf1_{\{N_y>0,\ N_z>0\}}\le(N-1)_+. \tag{9}
$$
For each sector count at most one earlier failed predecessor per failed site. Its earliest failure cannot be counted. In addition count at most one pair across the sectors. This accounts for a failure that would otherwise be lost when both sectors fail.

Choose two inserted locations too far apart for either to help the other. Require an empty core, both companion balls empty of residual points and the appropriate earlier locations empty to ensure uniqueness. If $C_0$ bounds the core volume and $R_0$ bounds the remaining required void, two-point Poisson insertion in (3) gives
$$
 P-F\ge\lambda^2\iint_{\rm separated} e^{-\lambda(C_0+R_0)}\,dp\,dq. \tag{10}
$$
The three counts in (9) use the three sets of pairs specified below. In particular every cross pair is ordered from $y$ to $z$.

## 4. The integral and its boxes

The following specifications give the basic lower sums. For the table above include the refinements of §9. From here on $u,U$ and $p,P$ denote bin endpoints for $u_*$ and $\rho$. The success probability no longer needs its own symbol. Dropping nonnegative parts of the new gains is allowed. Original matching limits and the compatibility of the older vertex, pair and triple payments are premises from the cited works.

In the Palm integral insert the other two anchors with $|xy|<|xz|<|yz|$. Writing $\mu=vR^d$, their radial measures multiply to $\mu\,d\mu\,d(\rho^d)$. The layer has length $R\,dt$. The fraction of allowed orientations is
$$
 w_2(\rho)=\tfrac12+\arcsin(\rho/2)/\pi,\qquad
 w_3(\rho)=\tfrac12+\rho/4 .
$$
Use the conditional angular law from here on. Changing variables to $\lambda=\mu/u_*^d,\ u_*=[2(Y+t)]^{-1}$ and including $\lambda^2$ from (7) or (10) gives the common measure
$$
 \frac{w_d(\rho)}{2v^{1/d}}
 u_*^{2d-1}\,du_*\,d(\rho^d)\,d(r^d)\,d(s^d)\,
 \lambda^{\nu-1}\,d\lambda,\qquad \nu=4+1/d . \tag{11}
$$
Here $r,s$ are the radii of the two inserted tests in their chosen sectors. They are ordered for a common sector. Each ordered pair has the ordinary Poisson insertion measure. All point sets used in these bounded boxes have a finite common observation window. The same truncation and limit arguments of the original payments therefore apply.

Use 17 equal $u_*$ bins in each interval between successive knots
$$
 \tfrac18,\quad\tfrac12,\quad 1/(2c),\quad
 (1+a-2c)/(2a(1-c)),\quad1.
$$
Omit the last bin adjoining one. For a bin $[u,U]$ ending at or below $1/(2c)$ keep $0\le\rho\le1$. Otherwise keep $1-(1/U-1)/a\le\rho\le1$. This ensures $2Y u_*\le1$. Use 20 equal bins $[p,P]$ in the retained range. The weight outside the last three differentials of (11) is bounded below by
$$
 w_d(p)\frac{(P^d-p^d)(U^{2d}-u^{2d})}{4d v^{1/d}} .
$$

Write $b=(\pi-\angle xzy)/(2\pi)$. It lies between $b_0=\arccos(P/2)/\pi$ and $1/2$ by the cosine rule. To lower-bound its mean put $z'=\cos\angle yxz$. Then
$$
 \angle xzy=\arccos\frac{1-\rho z'}{\sqrt{1+\rho^2-2\rho z'}}.
$$
This increases in $\rho,z'$ on $-1\le z'\le\rho/2$, and the allowed $z'$ increases with $\rho$ at every quantile. Use $\rho=P$ and the mean of the angles at the 24 upper quantiles $j/24$ for $j=1,\ldots,24$. For quantile $f$ take $z'=-\cos(f(\pi-\arccos(P/2)))$ in the plane and $z'=-1+(1+P/2)f$ in space. Convert the resulting upper angle to a lower mean $\bar b$, taking at least $b_0$.

### A reusable cap estimate

At a test point suppose the excluded balls have radii at most $M$ and the point is outside each. For distance $l\le M$ from the point, an excluded direction for a ball of radius $A$ at distance $D$ has cosine at least $(D^2+l^2-A^2)/(2Dl)\ge l/(2M)$. For $D\le M$ use $D\ge A$. For $D\ge M$ replace $A$ by $M$ and use monotonicity in $D$. Enlarge each cap to this common aperture. Rotating a cap by angle $\alpha$ adds at most $\alpha/(2\pi)$ in normalized area. In space condition on the projection radius into the plane of rotation, where azimuth is uniform.

If the directions to $z,x,y$ are visited in order with total rotation at most $\vartheta$, integrating the remaining fraction over $0<l\le k$ gives
$$
 h_N=k^d\left[\tfrac12-\frac{\vartheta}{2\pi}+c_d\frac{k}{M}\right],\qquad
 c_2=1/(3\pi),\quad c_3=3/16 . \tag{12}
$$
Indeed outside one cap the fraction is $1/2+\arcsin(l/(2M))/\pi$ in the plane and $1/2+l/(4M)$ in space. At a sector site of radius $r$ all center distances are at least $r$, giving $\vartheta\le4\arcsin(u_* /(2r))$ by the cosine rule. Use $M=M_i(r)$.

For explicit volumes let $\mathcal L(D,k;C)$ denote the part of the radius-$k$ ball outside a radius-$C$ ball at center distance $D$. It increases in $D,k$ by parallel sections and inclusion. In the partial overlap case set $t=(D^2+C^2-k^2)/(2D)$. Then
$$
 \mathcal L=k^d\left[1-\mathrm{cap}_d((D-t)/k)\right]-C^d\mathrm{cap}_d(t/C),
$$
where $\mathrm{cap}_2(x)=(\arccos x-x\sqrt{1-x^2})/\pi$ and $\mathrm{cap}_3(x)=(2-3x+x^3)/4$. These follow by slicing perpendicular to the line of centers. For disjoint or nested balls use the corresponding volume difference directly.

## 5. Bound the reference cost by watching the moving boundary

The following construction supplies $C_0$ in (10) and an upper bound $U(\lambda)$ for $\Psi$ in (7). Only the reference sweep is needed. A subscript $-,+$ on a radius indicates a lower or upper enclosure on the current shape box. For $P_x,F_x$ use respectively the maximum of the two lower bounds and the maximum of the two upper bounds on their branches
$$
 \rho u_*,\quad 1-2(1-\rho)u_*,\qquad
 (1-a)\rho u_*,\quad 1-[2-(2-a)\rho]u_*.
$$
The first and third increase in both variables. The second and fourth increase in $\rho$ and decrease in $u_*$. Use endpoints for $u_*,F_z=1-au_*$ and the monotone clamps in §2. Clip $X_+$ by $Z_+$ since $u_*\le X\le Z$.

Use 24 equal slabs of level $k$ from $u\max(p,1/(2c))$ to $B_z(u)$, where $B_z(u)$ uses that endpoint in §3. These cover every first entry. Indeed outside $C_i$, $D_i\ge\max(P_i,u_*)$ gives $k_i\ge\max(u_*/(2c),r_i)$, and $k_i<B_i\le B_z$ at an active center.

**Cumulative volume.** How much of a smaller ball appears as the centers separate? For $Z\ge X$ put $h=Z-X$. A radius-$X$ ball displaced by $t\le2X$ adds nothing outside the radius-$Z$ ball until $t>h$. Thereafter the displacement derivative of the added volume is
$$
 j_d X^{d-1}(1-\tau(t)^2)^{(d-1)/2},\qquad
 \tau(t)=\frac{t^2+X^2-Z^2}{2Xt},\qquad j_2=2/\pi,\ j_3=3/4 .
$$
Each parallel line adds length at unit speed exactly during partial overlap of its two intervals. These lines fill a transverse disk of radius $X\sqrt{1-\tau^2}$. The mean of $\tau^2$ from $h$ to $t$ is
$$
 M_2=\frac{t^2+th+h^2-6h(Z+X)+3h(Z+X)^2/t}{12X^2},
$$
by integrating the square, with $\tau(s)=s/(2X)$ if $h=0$. Concavity gives the upper extension
$$
 E(Z,X,t)=j_d X^{d-1}(t-h)_+(1-(d-1)M_2/2).
$$
Increase the union radii first. Add the ball at $x$ to the one at $z$, then bound the contribution at $y$ relative to either preceding ball. At each knot a volume upper bound is
$$
 H=Z_+^d+E(Z_+,X_+,U)+\min\{E(X_+,X_+,UP),E(Z_+,X_+,U(1+P))\}.
$$
The displacements are at most $2X_+$ because $X_+\ge U$. Use the running maximum of $H$ and put $C_0=H_0$. This also bounds Gupta's smaller core.

**Witness floor.** For a slab starting at $l$ set
$$
 Q_0=\max(U,X_-(l)),\quad P_0=\max(Q_0,Z_-(l)),\quad
 R_*=\max(Q_0,\sqrt{P_0^2-U^2}).
$$
Use (12) with $k=l,\ M=Z_+(l)$ and
$$
 \vartheta=\arccos\frac{R_*^2+P_0^2-U^2}{2R_*P_0}
       +2\arcsin\frac{UP}{2Q_0}
$$
to define $v_l$. Both angles are at most $\pi/3$. For the first, the adjacent lengths are at least $U$, and their included chord has length $U$. For the second, $UP\le Q_0$. Thus $\vartheta\le2\pi/3$ and the constant part of (12) is at least $1/6$. The uses of (12) in §§6 and 7 also have $U\le r$, giving the same positivity. To see the first angle bound divide distances by $u_*$. At the point of entry the distances to $z,x$ in those units are at least $P_0/U,Q_0/U$. Minimize the cosine first over distance to $x$ to obtain $R_*/U$ at the lower distance to $z$. The minimized cosine increases thereafter in the latter distance since $P_0\ge Q_0$. The second angle uses $\rho u_*/\max(u_*,X_-(l))\le PU/Q_0$. This comparison uses ratios. In physical coordinates the distance need not be at least $U$. At any true entry level $k$ the active radius is at least $k$ and $Z$ is the largest radius. The ratio $k/Z_+(k)$ is nondecreasing by the nonnegative intercepts of all the affine branches. Thus $v_l$ is valid throughout the slab and increases from one slab to the next.

**Supporting plane.** For a unit normal $e$ choose the center $i$ maximizing $e\cdot i+A_i(k)$. At $i+A_i(k)e$ the outward half-ball lies beyond the entire swept region. When $A_i$ is growing this is a genuine first entry with witness volume at least $k^d/2$. Distinct centers cannot claim a point away from a tie at first entry. For each center the normalized polar Jacobian is $dA_i^{d-1}A_i'\,dk$ times uniform surface probability.

The center $z$ wins on directions pointing away from $x,y$, of fraction $b\ge b_0$. Its assured growth interval is
$$
 I_z=(\max(U,1/(2c)),B_z(U)).
$$
The small radii surely grow on
$$
 I_x=\left(\max\!\left(\frac{C_{x,+}-P_{x,-}/2}{c},\frac{C_{x,+}-F_{x,-}}a\right),
 \min\!\left(\frac{P_{x,-}}{2-2c},\frac{F_{x,-}}{1-a}\right)\right).
$$
On the intersection every winning radius is growing. Each slope is at least $c$. For the slab $[l,h]$ let $t_z$ be its overlap length with $I_z$ and $t_x$ with $I_z\cap I_x$, zero on empty intervals. The Jacobian gives the following lower bound on mass with the half-ball guarantee,
$$
 W=b_0[(Z_-(l)+ct_z)^d-Z_-(l)^d]+
 (1-b_0)[(X_-(l)+ct_x)^d-X_-(l)^d].
$$
Use a fixed fraction $b_0$ of the sphere won by $z$ for the first term. In the remaining directions every winning radius is at least the smaller one.

First apply summation by parts to the cumulative bounds $H_i$. The weights $1,e^{-\lambda v_l}$ are decreasing, so the coefficients of these upper bounds are nonnegative. Then subtract the demonstrated half-ball saving, clipped to preserve nonnegative coefficients. For $\Delta H=H_{i+1}-H_i$ this gives
$$
 U(\lambda)=C_0+\sum_{[l,h]}
 \left[(\Delta H-W')e^{-\lambda v_l}
      +W'e^{-\lambda\max(v_l,l^d/2)}\right],\qquad W'=\min(W,\Delta H). \tag{13}
$$
We use a difference of cumulative upper bounds only as a cap on the saving. We do not need it to bound the actual slab mass.

## 6. Contacts at the larger ball

Divide $[1,B_z(U)]$ into 24 equal bins $[s,t]$ for the later radius $s'$. At each $s'$ take six equal bins in the earlier radial volume, writing $r'^d=1+j(s'^d-1)$ for $j\in[j_0,j_1]$. Each pair of bins has integrated mass $[(t^d-1)^2-(s^d-1)^2]/12$. Compute earlier endpoints $r,R$ using $(j_0,s),(j_1,t)$. The ratio $b'=r'/s'$ increases in $j$ and decreases in $s'$, so use the opposite radial endpoints for its lower and upper bounds.

Put $q_-=k_z(s,u)/s,\ q_+=k_z(t,U)/t$ with the endpoint replacing $u_*$. The ratio $k_z(s')/s'$ is nondecreasing. Contact is possible at angle $\tau$ when
$$
 \cos\tau\ge C(b',q)=\frac{1+(b')^2-q^2}{2b'},\qquad q=k_z(s')/s'.
$$
The right side decreases in $q$ and is convex in $b'$. Take $\theta$ as arccos of its maximum at the ratio endpoints with $q_-$, and $\alpha$ as arccos of its minimum with $q_+$, attained at $\sqrt{1-q_+^2}$ clipped to the ratio interval. If the maximum were at least one, assign zero near mass. The program requires strictly interior cosine bounds before evaluating these expressions and stops on failure. Then $\tau\le\theta$ ensures contact and $\tau>\alpha$ ensures separation. In particular $0<\alpha\le\pi/2$.

### Angles and marks

Conditional on $\tau$, take a uniformly oriented great circle and a uniform initial phase, advancing by $\tau$. The density of $\tau$ on $[0,\pi]$ is $1/\pi$ or $\sin\tau/2$. In the plane the circle is fixed up to orientation. Directions outward from both other centers occupy an arc of length at most $\pi$ and mean $2\pi b$, by uniform azimuth in the plane of the anchors. Enlarge it by $\eta=\arcsin(u/(2t))$ at each end. The projections toward the other anchors are then at most $\sin\eta$, so both points have $z$ nearest.

Write $c(\theta)=\theta/\pi$ or $(1-\cos\theta)/2$ for the near probability. Under $\tau\le\theta$ put
$$
 \ell=\frac{\mathbb E[(\tau-\eta)_+]}{2\pi},\quad
 \bar\tau=\mathbb E[\tau],\quad \epsilon=\ell+\frac{2\eta-\bar\tau}{2\pi}.
$$
The conditional means $\bar\tau$ are $\theta/2$ and $(\sin\theta-\theta\cos\theta)/(1-\cos\theta)$. The positive-part expectations are $(\theta-\eta)_+^2/(2\theta)$ and
$[\sin\theta-\sin(\min(\theta,\eta))-(\theta-\eta)_+\cos\theta]/(1-\cos\theta)$.

Use (12) with $k=k_z(r,u), M=r,\ \vartheta=4\arcsin(U/(2r))$. On the outward arc use the stronger floor
$$
 h_E=\max\{h_N,k^d(1/2+c_d k/(dr))\}. \tag{14}
$$
The marked angular lower weight for (7) is
$$
 c(\theta)\big[(b-\ell)m_\lambda(h_E)+\epsilon m_\lambda(h_N)\big]. \tag{15}
$$
Indeed when both phases may be in the enlarged arc their overlap fraction is at least $b+(2\eta-\bar\tau)/(2\pi)$ on average. When the first must be outward, at most $(\tau-\eta)_+$ of the old arc is lost. Count the smaller mark on every eligible pair and add the difference on this latter event. Both coefficients in (15) are nonnegative since $b\ge1/3,\theta\le\pi/2$ and $\bar\tau-2\pi\ell\le\eta$.

**Proof of (14).** Put $z=0$, the first point at $re$, and $e\cdot x,e\cdot y\le0$. A displacement $lw$ with $e\cdot w\ge0$ is safe by projection. In the extra band $-l/(2r)\le e\cdot w<0$, the new position has length at least $r$ and deviates from $e$ by $\beta\le2\arcsin(l/(2r))\le\pi/3$. It is safe if its direction still points away from both anchors.

In the plane the safe arc containing $e$ has length at least $2\pi/3$, so at least one of the two transverse choices is safe. In space azimuth about $e$ is uniform. A center at backward elevation $\delta_i$ from the tangent plane forbids no azimuth if $\delta_i\ge\beta$. Otherwise its forbidden interval has half-width $\pi/2-\epsilon_i$ where $\epsilon_i=\arcsin(\tan\delta_i/\tan\beta)$. If one interval is empty or $w'=\epsilon_1+\epsilon_2\ge\pi/3$, the forbidden union has length at most $4\pi/3$. In the remaining case let $\gamma'$ be the angle between the projected centers. Their actual separation is at most $\pi/3$. By the spherical cosine rule and arithmetic-geometric means,
$$
 4\sin^2(\gamma'/2)\le(\cos\delta_1\cos\delta_2)^{-1}
 \le1+\tfrac32(w')^2\le1+\sqrt3\,w'\le4\sin^2(\pi/6+w'/2).
$$
Use $\tan\delta_i\le\sqrt3\sin\epsilon_i$ and for the last step the derivative $2\sin(\pi/3+w')\ge\sqrt3$. Hence $\gamma'\le\pi/3+w'$. The two forbidden intervals lie in an arc of length at most $\max(\pi,\pi-w'+\gamma')\le4\pi/3$, allowing for containment. At least one third is safe. The entire extra band has spherical fraction at least $l/(2\pi r)$ or exactly $l/(4r)$ respectively. Integrating a fraction $1/d$ proves (14).

### Costs for both comparisons

The near selection consists of pairs in the enlarged arc at separation at most $\theta$. It is a deterministic subset for each later location. In space almost every pair determines its own oriented great circle. In (8) use $K=k_z(t,U)$, $V=\mathcal L(t,K;t)$, $A=(t^d-1)$ times the mean of $c(\theta)$ across the six bins, and $m=m_{\lambda_+}(\max h_E)$ for the upper intensity endpoint $\lambda_+$. These bounds apply to the aggregate of the chosen marks.

For (10) in the plane take both points in the enlarged arc at separation greater than $\alpha$. Its angular probability is
$$
 \left(b+\frac{2\eta-\alpha}{2\pi}\right)^2 . \tag{16}
$$
Indeed for length $w=2\pi b+2\eta$ the overlap at separation $\tau$ is $[(w-\tau)_++(w+\tau-2\pi)_+]/(2\pi)$. Integrate from $\alpha$ to $\pi$ using $\alpha\le w\le4\pi/3<2\pi-\alpha$.

For a fixed later failure require no earlier eligible location before the proposed predecessor. Let $\alpha_*$ be the least of the six $\alpha$ values. Earlier eligible locations avoid an interval of half-width $\alpha_*$ about the later direction. The empty companion ball at the predecessor already excludes half-width $\phi=2\arcsin(k_z(r,u)/(2r))$ around its own direction at every earlier radius. To see this, $k_z(s')/s'\ge1-1/(2s')$ implies $1-q^2\le1/s'\le b'$ because the earlier radius is at least one. Hence $C(b',q)\le C(1,q)$. The same observation gives $\phi\le\alpha_*$ using $q_+$ at the upper radius.

Here eligibility for the fixed later site uses membership of the common enlarged arc and the far angle for the candidate's own radial bin. The two excluded intervals remove at least $\min(w,\alpha_*+\phi)$ of the arc. Between their centers of separation at least $\alpha_*$ they cover either the full sum of half-widths or the entire middle segment. In the latter case at least $\phi$ more is removed at the ends unless the arc runs out. Thus one may use
$$
 R_0=\mathcal L(R,k_z(R,U);1)+\mathcal L(t,K;1)
 +\left(\tfrac12+\frac{2\eta-\alpha_*-\phi}{2\pi}\right)(R^2-1). \tag{17}
$$
Each counted failure has at most one qualifying predecessor, as required in (9).


## 7. Contacts at the other end

On the same shape box let
$$
\begin{aligned}
 P_-&=1-2U(1-p),& P_+&=1-2u(1-P),\\
 F_-&=1-U[2-(2-a)p],& F_+&=1-u[2-(2-a)P],\\
 C_y^-&=\max(u,P_-),& T&=\max(U,P_+),\\
 B^-&=\min(P_-/(2-2c),F_-/(1-a)),&\delta&=(2-a)(1-p).
\end{aligned}
$$
Keep only $T<s<B^-$ when $T<B^-$ and $\delta<1$. This restriction also applies to the count of earlier positions in this sector. The omitted points remain in the full problem. Define $k_-,k_+$ by using the upper and lower $P,F$ respectively in $k_y$. Their ratios to distance are increasing. Use ten equal radial bins. For $[r,R],[s,t]$ with $r\le s$ use mass $(R^d-r^d)(t^d-s^d)$, halved on a common bin.

### Arcs shared by both radii

The directions from $x,z$ toward $y$ have separation at most $A=\arccos(p/2)$ since $(\rho^2+D^2-1)/(2\rho D)\ge\rho/2$. For both radial bins sufficient lower projections on these two directions are
$$
 t_x=-\frac{pu}{2t},\qquad
 t_z=\max\left(\frac{1-u^2-r^2}{2ur},\ \delta-(1-\delta^2)\frac{u}{2t}\right).
$$
Indeed at radius $s'$ and separation $L$ from $y$ to $z$ the required second projection is $(M_y(s')^2-(s')^2-L^2)/(2s'L)$. It decreases in $L$, so insert $u_*$. For the branch $M_y=1$ the result decreases in $s',u_*$ when both are at most one. For $s'>1$ the other branch dominates. In that branch use $(2-a)(1-\rho)\le\delta$ and $u_*/s'\ge u/t$. For the stronger outward guarantee take $t_x=0,\ t_z=\max((1-r)/u,\delta)$. The entire outward half-ball is then safe by projection. For $r<1$, compare the first terms of the two thresholds by
$$
 \frac{1-r}{u}-\frac{1-u^2-r^2}{2ur}=\frac{u^2-(1-r)^2}{2ur}.
$$
If $u<1-r$, the outward threshold exceeds one and there is no outward mass. Otherwise the difference is nonnegative. For $r\ge1$ the first ordinary term is nonpositive. In every case the outward choice also dominates the second ordinary term.

Use a single admissible arc with lower mean length $w$. When either threshold reaches one, take zero. In the plane the intersection of the intervals along the shorter path between centers gives
$$
 w=\max(0,\min(2X,2Z,X+Z-A)),\qquad X=\arccos t_x,\quad Z=\arccos t_z .
$$
In space for $t_z\le0$ enlarge the common outward arc at each end by $-\arcsin\max(t_x,t_z)$ as in §6, giving $w=\pi-A-2\arcsin\max(t_x,t_z)$. For $t_z>0$ require nonnegative projection on the first axis and projection at least $t_z$ on the second. Their intersection on a random great circle is a single arc or empty. Removing a band of area fraction $t_z/2$ from the common hemispheres gives one bound. Alternatively, at each latitude of the second cap at least half the azimuth lies in the first hemisphere since the axes have nonnegative dot product. Thus take
$$
 w=\max(\pi-A-\pi t_z,\ \pi(1-t_z)/2).
$$
The outward thresholds give $w_E\le w$. The true outward event is contained in the true ordinary event. Their individual lower bounds need not come from nested choices of arcs. Use all pairs satisfying both ordinary projection inequalities at each endpoint when selecting predecessors. Upgrade the mark on the outward event.

### Nearby pairs

Use $\theta=2\arcsin(k_-(s)/(2s))$. For the true later radius $s'$ we have $q=k_y(s')/s'\ge1-T/(2s')$. Thus $1-q^2\le T/s'\le b'$ for the true ratio $b'$ of earlier to later radius. The cosine comparison in §6 proves sufficiency. Lower-bound the joint angular mass of both directions in the arc and $\tau\le\theta$ by
$$
 \mathcal A(w,\theta)=
 \begin{cases}
  \theta(w-\theta/2)_+/(2\pi^2),&d=2,\\
  [w(1-\cos\theta)-\sin\theta+\theta\cos\theta]_+/(4\pi),&d=3 .
 \end{cases}
$$
This integrates the overlap lower bound $(w-\tau)/(2\pi)$ against the separation density and then takes the positive part.

In (12) use $k=k_-(r)$, $\vartheta=4\arcsin(U/(2r))$ and $M=\max(1,r+\delta U)$. To justify the endpoint choice, first apply (12) at the true smaller radius $r'\in[r,R]$ with $k_-(r')$ and $M(r')=\max(1,r'+\delta U)\ge M_y(r')$. Since $T<B^-$ forces $P_+,F_+>0$, both $k_-(r')$ and $k_-(r')/M(r')$ are nondecreasing. The angular bound decreases with $r'$. The bracket in (12) is nonnegative since $U\le r$. Hence the left endpoint gives a lower bound for the whole bin. Put $h_E=\max(h_N,k^d/2)$. With $a_0=\mathcal A(w,\theta), a_1=\mathcal A(w_E,\theta)$, use the angular weight
$$
 (a_0-a_1)m_\lambda(h_N)+a_1m_\lambda(h_E).
$$
In (8) use $K=k_+(t)$, $V=\mathcal L(t,K;t)$, $A=c(\theta)(t^d-T^d)$ and $m=1$. The later bin alone determines $G$.

For speed combine marks with common $G$ and angular-times-radial weights $w_i$. Put $H_j=\sum_i w_i h_i^j$, $h=H_2/H_1$. For $H_1>0$ use
$$
 \sum_i w_i m_\lambda(h_i)\ge (H_1/h)m_\lambda(h).
$$
This is Jensen with weights $w_i h_i$ under the integral $m_\lambda(h_i)=\lambda h_i\int_0^1e^{-\lambda h_i z}\,dz$. Zero total contributes nothing.

### Separated pairs in the plane

For two failures in this sector take
$$
 \alpha=\arccos\max\left(r/(2t),\sqrt{1-(k_+(t)/t)^2}\right).
$$
The contact cosine is at least both entries by the arithmetic-geometric mean inequality. The common arc at separations above $\alpha$ therefore gives mass at least $(w-\alpha)_+^2/(4\pi^2)$ as in (16), since $w\le4\pi/3$. Require no other eligible position before the first site. Here and for the cross pair below, eligibility at $y$ means membership in $T_y$ with $T<D_y<B^-$. At $z$ it means membership in $T_z$ with $1<D_z<B_z(U)$. Use every earlier position in the indicated region, even outside the projection arcs for a particular bin. At any earlier radius the fraction permitted by the nearest-$y$ comparison to $x$ is at most $2/3$ since $|xy|\le T$. Thus
$$
 R_0=\mathcal L(R,k_+(R);C_y^-)+\mathcal L(t,k_+(t);C_y^-)+\tfrac23(R^2-T^2).
$$

For one failure in each sector pair every $y$ bin $[r,R]$ with every one of ten equal $z$ bins $[s,t]$ in $[1,B_z(U)]$. Use the full product mass. Require both projections along the line of centers, each pointing away from the opposite center, to be at least
$$
 \chi=\left[\frac{\max(k_+(R),k_z(t,U))-u}{r+s}\right]_+ .
$$
This forces separation by projection. For $y$ use the planar arc formula with radial extremes $r,R$ and increase $t_z$ to $\max(t_z,\chi)$. For $z$ use the same formula with thresholds $0,\chi$ and angle upper bound $2\arcsin(P/2)$. Multiply the two arc fractions. Require each inserted point to be the first eligible location of its sector, giving at most one cross pair. The earlier directions at $z$ likewise occupy at most $2/3$ by comparison to $x$. Use
$$
 R_0=\mathcal L(R,k_+(R);C_y^-)+\mathcal L(t,k_z(t,U);1)
          +\tfrac23(R^2-T^2+t^2-1).
$$
In both separated calculations the core contributes once through $C_0$. For fixed second bin in each sum, replace its additional costs $R_0$ by their angular-times-radial weighted mean before exponentiation. Convexity ensures a lower bound.

## 8. Protect the maximum before averaging

It remains to integrate (7) and, for the joint planar row, the smaller of (7) and (10). Here is the full one-dimensional rule, including how to avoid a choice based on the wrong averages.

**Orientation.** At fixed intensity the nearby expression is affine increasing in $b$ by (15). For the separated expression the only dependence on $b$ is the square in (16). Replace it by its tangent at $b_0$, an increasing nonnegative affine minorant since $2\pi b_0\ge2\pi/3>\alpha$. The minimum of the two resulting affine functions is increasing and concave. It therefore dominates its chord on $[b_0,1/2]$. If $I_0,I_1$ are lower integrals at the endpoints on an intensity bin, take
$$
 I_0+\frac{\bar b-b_0}{1/2-b_0}[I_1-I_0]_+ .
$$
The positive part is legitimate because the true endpoint integrals of these minorants are nondecreasing. For either ordered row simply evaluate the affine expression at $\bar b$.

**Intensity.** Keep $[1/16,16]$ with knots $2^{j/4}$, $-16\le j\le16$. On $[l,t]$ use the chord $B(\lambda)$ of the decreasing convex cost in (13) as an upper bound. Move one extra power into the measure $\lambda^\nu d\lambda$ in (11). Its mass and barycenter are
$$
 S_0=\frac{t^{\nu+1}-l^{\nu+1}}{\nu+1},\qquad
 m=\frac{t^{\nu+2}-l^{\nu+2}}{(\nu+2) S_0}.
$$
The remaining factors, excluding fixed radial and angular weights, are
$$
 e^{-\lambda(B(\lambda)+G)}\int_0^h e^{-\lambda r}\,dr,
 \qquad e^{-\lambda(C_0+R_0)}/\lambda .
$$
Both are log-convex. For the first use Hölder for the integral and $B'\le0$ for the quadratic exponent. For the second use convexity of $-\log\lambda$. For an ordered sum, multiply the value at $m$ by $S_0$. For a joint comparison take the ordinary tangents at $m$ to each of the **two full weighted sums**, then their minimum $f$. Let $L_f$ be the chord of $f$. Use the larger of zero and
$$
 S_0 L_f(m)+l^\nu\frac{t-l}{2}\big(f((l+t)/2)-L_f((l+t)/2)\big).
$$
Indeed the concave excess $f-L_f$ dominates the triangle with its midpoint height. This completes the integral lower sum.

## 9. Retaining the higher powers

The following refinements use the same proof through (6). In particular all contacts still pay for one gain and the planar maximum is still protected before averaging.

**Exact displacement cost.** In §5 replace the upper extension $E(Z,X,t)$ by $\mathcal L(t,X;Z)$ from §4. Use zero for internal containment and $X^d$ for disjoint balls. If interval arithmetic cannot distinguish a tangency from strict overlap, the displacement derivative in §5 gives the safe upper bound
$$
 \min\{X^d,\ j_d X^{d-1}(t+X-Z)_+\}.
$$

**A common multiplier.** On an intensity bin $[l,t]$ write the ordered sum of §8 after removing $e^{-\lambda B(\lambda)}$ as $A(\lambda,b)$. More explicitly, after the grouping of marks in §7, write
$$
 A(\lambda,b)=\sum_i w_i(b)\,e^{-\lambda G_i}\frac{m_\lambda(h_i)}{\lambda}.
$$
Each $i$ denotes one nearby mark contribution. Its weight $w_i(b)$ includes the radial mass and angular coefficient, with the grouped weight $H_1/h$ where applicable. The outer shape weight in (11) and the intensity measure are applied only after the comparison at this shape. For fixed $b$ the sum is positive and log-convex in $\lambda$. For fixed $\lambda$ it is affine increasing in $b$. Before the linearization in (7), the common increase of the **logarithm** is at least $\lambda^3 A(\lambda,b)$, with two powers from insertion and one from the mark. Restoring the outer exponential in (5) permits multiplication of the ordered integrand by
$$
 R(\lambda^3 A(\lambda,b)),\qquad R(z)=\int_0^1 e^{uz}\,du=\frac{e^z-1}{z},\quad R(0)=1.
$$
Since $R$ increases, in the plane use just $R(l^3 A(\lambda,b_0))$. This leaves the ordered integrand affine in $b$, as required by §8. In space first average the convex increasing expression $\exp(\lambda^3 A(\lambda,b))-1$ by Jensen in $b$. The common cost bound is independent of the orientation. Thus one may evaluate $A$ at $\bar b$ and multiply by $R(l^3 A(\lambda,\bar b))$.

Both factors are log-convex in $\lambda$. Indeed $R$ is increasing and log-convex by its integral representation, and the argument $l^3 A$ is convex. Thus the same time tangents remain valid. For the derivative use $R'(z)=(e^z-R(z))/z$ at $z>0$.

**Integrate the minimum near its corners.** In the planar joint calculation let $f$ again be the minimum of the two full time tangents. Subdivide the intensity bin at any ordered interior nodes. On each subinterval use the mass and barycenter from §8 with the new endpoints. Multiply that mass by the positive part of the chord value at that barycenter. This lower-bounds the integral because $f$ is concave and the true gain is nonnegative. Choose nodes near the crossing of the two lines and their two zeros, rounding their fractions of the bin down to multiples of $2^{-16}$. Omit indeterminate or external cuts. Accuracy of the predicted crossings affects only the size of the gain.

**Grids.** Add a first $u_*$ segment $[1/64,1/8]$ and use intensity knots $2^{j/N_\lambda}$ for $-5N_\lambda\le j\le 5N_\lambda$. The other box rules are identical, with the six bin counts in §8 denoted by $N_u,N_\rho,N_s,N_r,N_l,N_\lambda$. Use $N_y$ bins for both radial grids in the cross term and for the second sector. In §6 replace the six equal $j$ bins by $N_r$ bins and the mass denominator $12$ by $2N_r$. The angular mean still uses 24 quantiles. The total shape count in each dimension is $(5N_u-1)N_\rho$.

The program is [contacts.py](contacts.py). Use Python with python-flint 0.9.0. A short implementation check is

~~~sh
python3 -IB contacts.py --grid 4 5 6 3 7 2 --y 4
~~~

On these 95 boxes per dimension the integer floors are $3688755065370$ for the planar joint comparison, $3989291401573$ for the planar ordered one and $1119978130946$ for space. The denominator remains $10^{17}$. For the table at the start of this note use

~~~sh
python3 -IB contacts.py --prec 160 --grid 42 52 62 12 60 8 --y 24
~~~

The shape count is 10,868 per dimension. To check the rounded numerators at a second precision, [recompute.py](recompute.py) also runs the calculation at 224 bits. This comparison checks arithmetic stability. The probability model and its geometric estimates need separate mathematical review.
