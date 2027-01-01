# A further contribution from pairs in space

This proof concerns $d=3$, $a=3/4$, $c=33/50$ and $B=2c-1=8/25$. Its three terms together replace the spatial pair terms in PAIRS.md. Their sum has the same units as the layer integral in ENDPOINT.md and receives the factor $m_3$. The triple calculation of TRIANGLE.md still applies in full. All references to ordinary prices below mean the original capped prices with these parameters.

## Finite prices and the triple charge

Write $r_u$ for the nearest distance of vertex $u$, $D=|u-v|$, and
$$
O_{uv}=(a r_u+D-a r_v)/2.
$$
Assume distinct distances, which occur almost surely. For a mutual nearest pair $v,w$ of length $r$, let $z$ be its nearest outsider, at distance $L$ from the pair. Let $Z$ be the distance from $z$ to the nearest point outside $\{v,w,z\}$. An empty outside set gives infinite distance. Any single-linkage triple with $v$ or $w$ must be this very triple, by the strict isolation inequalities. Call it active if
$$
Z\ge J(L,r)=\min((1+a)L-ar,2cL).
$$
Here $J(L,r)>L$, so this condition already ensures isolation. We retain only active triples for charging purposes.

Start with $T_{uv}=O_{uv}$. Replace it by $D-r/2$ if $v$ is in such a mutual pair, $u\ne w$, and either
$$
Z<J(L,r),\qquad\text{or}\qquad u\ne z\ \text{ and }\ Z<2L-r.
$$
The replacement increases the test weakly since $a r_u+(1-a)r\le D$. Call an edge marked if either endpoint is the nearest neighbor of the other. Put
$$
F_v=\min\left(c r_v,\min_{i:\,vi\ {\rm marked}}T_{vi}\right),\qquad
P_{uv}=\begin{cases}
T_{uv} & uv\ {\rm marked},\\
\max(T_{uv},\min(D/2,D-F_v)) &\text{otherwise},
\end{cases}
$$
and take the new vertex price $\bar y_u=\min(c r_u,\min_{v\ne u}P_{uv})$.

These prices dominate the ordinary ones. They satisfy $\bar y_v\le F_v$, and the two prices in a mutual pair remain exactly $r/2$. Every edge pays its two vertex prices. If any test was raised in the second step, its value is at most $D-F_v$ for the opposite endpoint $v$. If only the first step raised a test, its value $D-r/2$ leaves the full price of the opposite mutual endpoint. Otherwise the two ordinary tests sum to $D$.

To check the triple estimate, use physical lengths and set $Y=J(L,r)/2$, $\sigma=L-r/2-Y$ for a triple with shortest pair of length $r$ and third vertex $z$. At an active triple $\bar y_z\le Y$ because its marked test toward the nearer endpoint is still ordinary. The required internal slack and the deterministic outgoing charge proof of TRIANGLE.md therefore hold with the new prices.

Every positive layer $t$ in that integral requires $Z\ge 2(Y+t)$ by the void at $z$, so all counted triples are active. For an outsider $p$ testing toward a triple vertex $i$, the second step alone cannot invalidate a guard $\min(D/2,D-\bar y_p)\ge m_i$. The original proof checks $m_i\le D/2$ and uses the cap and $O_{pi}$. If the new price exceeds the ordinary test on this edge without a first-step replacement, the price is at most $D/2$. A first-step replacement toward an active triple can occur only toward its shortest pair with $Z<2L-r=2(Y+\sigma)$. Then $t\le\sigma$, so $m_i=r/2$ there. The replacement $\bar y_p\le D-r/2$ suffices by itself. This proves that every sufficient event in the triple integral remains sufficient.

The local transfer in DUAL.md is unchanged in substance. All tests are at least $(1-a)D/2$. A bounded nearest distance therefore bounds every search for the price or for $F_v$. When testing toward a mutual pair on an edge of bounded length and the tester is outside that pair, it supplies the bound $L\le D$. Checking the first step then takes only the nearest outsider and a search of radius at most $2L$ from that outsider. The same reasoning applies to the bounded searches for outside prices in the triple proof. After truncation the scores are bounded local functions, and nonnegative truncations give the claimed limit.

## Three events adding to the vertex estimate

Normalize by the tagged nearest distance, so the tag is at 0 and its nearest point $e$ is at distance 1. At a layer $0<x<B$ put
$$
b=1-x/a,\qquad h_t=b+(t-1)/a,\qquad m=1+x/(1-a).
$$
At radius $t$ the ordinary test for the tag to reach $(1+x)/2$ requires a nearest distance at most $h_t$, automatically true when $t\ge m$. In every event below the tag fails an ordinary test, passes all new tests, and all points apart from the indicated pair pass their ordinary tests. A void condition refers only to the residual Poisson process after the insertions. Set $\mu(p)=\min(|p-v|,|p-w|)$.

**Event 0.** Insert $v$ at radius $1<s<m$ and $w$ at distance
$$
h_s<r<\min(s,2s-1-x)
$$
from $v$, with $|w|\ge s$. Require the radius-one origin ball void as usual. Also require voids about $v,w$ as specified next and require $e$ outside those two balls. Require a residual witness within $b$ of $e$.

* For $s<1+x$ use radius $r$ at both centers. For every residual point $p$ with $\mu(p)<s$, require a neighbor other than the pair within $\min(h_{|p|},\mu(p))$. This rule applies also beyond radius $m$. The pair is mutual. If its nearest outsider is the tag, $e$ is closer to the tag than $s$. If it is $e$, its witness is closer than $r$. If it is another point, the extra rule gives a closer neighbor. Thus $Z<J(L,r)$, and the two tests toward the pair pass because $r\le 2s-1-x$.
* For $s\ge1+x$ use radius $r$ at $v$ and
  $$
  j=2r-2s+1+x
  $$
  at $w$. Here $1-x\le j\le r$. The nearest neighbor of $v$ is $w$ and $j\le r_w\le r$, with no mutuality required. Consequently $F_v\le r-r_w/2$ and $F_w\le r/2$, using the two marked tests. Both tag edges are unmarked and have length at least $1+x$. The second price step now suffices since $s-r+r_w/2\ge(1+x)/2$ and $s-r/2\ge(1+x)/2$.

**Event 1.** Put $v=e$ and insert $w$ with $b<r=|w-v|<1-x$ and $|w|\ge1+a(r-b)$. Insert $q$ at distance $r<L<1$ from the pair, on either of the two spheres outside the other ball. Require $|q|\ge1$ and a void in the union of the unit ball at the origin and the two radius-$L$ balls at the pair. Require a residual witness within $2L-r$ of $q$ making both $q$ and the witness pass their ordinary tests. The pair is mutual with nearest outsider $z=q$, distinct from the tag. Hence the first price step applies at the tag.

**Event 2.** Use the same $v=e,w,r$ conditions. Insert $q$ at radius
$$
1<U<1+a(1-r)=J(1,r)
$$
with $\mu(q)\ge1$. The equality holds since $r>b$ and $x<B$. Require a void in the union of the radius-$U$ origin ball and the two unit balls at the pair. The tag is the first outsider, and $q$ ensures $Z<J(1,r)$. Require a residual witness within $h_U\le1$ of $q$. Its radius is at least $U$, so it also passes its ordinary test.

In events 1 and 2, $w$ passes the ordinary test by its radius. The test toward $e$ changes from a failure to success since $b<r\le1-x$. In event 0 only the indicated pair can fail ordinary tests, $v$ fails and is the closest failure, and it identifies $w$ uniquely. In the other two events $e$ fails and identifies $w$ uniquely. The location of the first outsider distinguishes the two events, and the additional insertion in each case is unique. Thus the integrals have no multiplicity factor and add to any valid lower bound on survival of the ordinary prices.

## Probability lower bound

Normalize volumes by $4\pi/3$. With the nearest-distance weighting of ENDPOINT.md, the scaled intensity $\lambda$ has gamma shape $4/3$ and rate one. The two insertions give shape $p=10/3$ and the radial factor $9\,(4/3)(7/3)=28$. Include the origin unit ball in all void volumes, since the gamma density supplies that initial exponential.

For each remaining point that needs a neighbor, omit its test whenever a fixed point already supplies the required neighbor. In near event 0, the part with $\mu(p)<s$ is called the shell. Its candidates have threshold $\min(h_{|p|},\mu(p))$. All other candidates lie at radius $t<m$ with threshold $h_t$. In every case the witness regions used below are free of candidates. For the shell this follows because $b<r\le\mu(p)$ at a witness, and $e$ supplies its neighbor. Adding points in a witness region can only preserve or create success of the candidate tests. Conditioning on its complement, occupation therefore contributes a factor at least $1-e^{-\lambda W}$ for a lower witness volume $W$.

Use the sweep inequality (1) of TRIANGLE.md, ordering all candidates by threshold. Its proof works verbatim for a bounded set of candidates with bounded thresholds and null level sets, here subsets of finite unions of spheres. The largest volume added between successive threshold knots tends to zero by continuity of the cumulative volume. Each candidate $p'$ contributes a cost $e^{-\lambda V(p')}$ per unit volume in the exponent multiplied by $-\lambda$, where $V(p')$ is a lower bound for the volume of its search ball outside the prescribed void and earlier candidates.

Let $H_0$ bound the void volume above, and in the shell case let $H_i$ bound the volume of the void plus shell candidates up through successive threshold knots. Use suffix minima to make these upper bounds nondecreasing. Let $w_i$ be nondecreasing lower available volumes on successive shell slabs. The shell and void cost is bounded above by
$$
H_0+\sum_i(H_{i+1}-H_i)e^{-\lambda w_i}.
$$
Indeed, the coefficients after collecting the cumulative volumes are nonnegative. Elsewhere the sum is empty. Write $C$ for the remaining candidate set, outside the shell.

Put $H=(3H_0+H_{\rm last})/4$ and $f_\nu(h,W)=h^{-\nu}-(h+W)^{-\nu}$. For fixed inserted locations the integrated success factor is at least
$$
\frac1{\Gamma(p)}\int_0^\infty \lambda^{p-1}e^{-\lambda H}(1-e^{-\lambda W})
\exp\left[-\lambda\left(H_0-H+\sum_i(H_{i+1}-H_i)e^{-\lambda w_i}
+\int_C e^{-\lambda V(p')}\,dp'\right)\right]d\lambda.
$$
Normalize the measure before the last exponential and apply Jensen's inequality. With $A=f_p(H,W)$ the resulting lower score is
$$
A\exp(-p\,R_*/A),\qquad
R_*=(H_0-H)f_{p+1}(H,W)+\sum_i(H_{i+1}-H_i)f_{p+1}(H+w_i,W)
+\int_C f_{p+1}(H+V(p'),W)\,dp'.
$$
Take zero at $W=0$. Only the last integral still needs an upper bound.

For fixed locations the integral before Jensen is increasing and concave in the formal parameter $W\ge0$. This fact holds for all knots, even beyond the witness volumes that the locations permit. At a feasible lower $W$ we may interpolate between lower scores at neighboring knots, using a constant after the last knot. Taking running maxima at the knots is also valid. This saves recomputing the last integral for every orientation and witness level.

## Radial coordinates and boxes

The following substitutions use two unit variables $z,\eta$. In event 0 set $s=1+xz/(1-a)$ and interpolate $r$ with fraction $\eta$ between its two bounds. In event 1 set $L=1-x(1-z)/a$ and interpolate $r$ from $b$ to $\min(1-x,L)$. In event 2 make the same interpolation with the auxiliary $L$ but use $U=1+a(1-L)=1+x(1-z)$ as actual radius. The Jacobians for the two radial variables, in order, are
$$
\frac{x^2\min(1-z,1-a+(2a-1)z/(1-a))}{a(1-a)},\quad
\frac{x^2\min(z,1-a)}{a^2},\quad
\frac{x^2\min(z,1-a)}a .
$$
The density also has the factor $28 r^2$ times $s^2,L^2,U^2$, respectively. In far event 0 the smaller void radius satisfies
$$
j=1+x\left(1-2(1-\eta)(1-z)/a\right).
$$

From here on, lower and upper case letters denote box endpoints. Use $[x,X]$ for the layer, $b=1-X/a$, $[r,R]$ for the pair length, $[s,S]$ for $|v|$, $[u,U]$ for the radius of the void about the origin. In event 0 take $u=U=1$, and in events 1 and 2 take $s=S=1$. In event 1 the actual first outsider distance lies in $[l,L]$. The code also uses $[l,L]=[s,S]$ for event 0 and $[l,L]=[u,U]$ initially for event 2, resetting them to $1,1$ there after saving $u,U$. In far event 0 write $[j,J]$ for the range of the smaller void radius, with $J\le R$.

For an interpolation bound on $r$, first bound its two endpoints and interpolate those bounds with the ends of the $\eta$ interval. The endpoint functions increase weakly with $z$ and are affine in $x$ on either side of the split $z=1-a$. The same corner calculation bounds $j$, increasing in both $z$ and $\eta$. For events 1 and 2 set $D=1+X\min(z_{\rm hi},1-a)\eta_{\rm hi}$, an upper bound on the required radius $1+a(r_{\rm actual}-b_{\rm actual})$ of $w$.

Integrate each Jacobian exactly on its box. Use the lower radii for the first squared radial factor. For the pair factor integrate the square of the lower interpolation bound in $\eta$, whose average on a bin with lower bounding values $r,r'$ at its two ends is $(r^2+rr'+r'^2)/3$.

## Geometric formulas

The implementation uses
$$
A(P,Q,D)=\arccos\frac{P^2+Q^2-D^2}{2PQ},\qquad f(\alpha)=(1-\cos\alpha)/2,
$$
with clamped cosines. Let $G(P,Q,D)$ be the largest angle allowed by adjacent sides at least $P,Q$ and opposite side at most $D$. With $p=\max(P,Q)$ and $q=\min(P,Q)$ this is $A(p,\max(q,\sqrt{[p^2-D^2]_+}),D)$. Minimize the cosine in the second side first. Its minimum then increases with the first side above $p$. If the second side also has upper bound $Q_1$ and the first lower bound is the larger, clamp the square root to $[q,Q_1]$ instead. On the additional branch the cosine increases since the first side exceeds $Q_1$. This last clamping also works when $Q_1\le D$ by direct differentiation. Write $I(p,q,d)$ for the normalized ball intersection volume. Adding the two plane caps uses
$$
I(p,q,d)=p^3 C(\cos A(p,d,q))+q^3 C(\cos A(q,d,p)),\qquad
C(t)=(2-3t+t^3)/4 .
$$

For two spherical caps of radii $\alpha,\beta$ and separation $\theta$, the fraction avoiding both is denoted $E(\alpha,\beta,\theta)$. This fraction decreases weakly as either radius or the separation increases. For the separation claim, reflect across the bisecting plane between the old and new axes of the moving cap. When the new axis is closer to the fixed one, this reflection maps the old intersection lost into the new intersection gained.

Use $u=\cos\alpha$, $v=\cos\beta$, $t=\cos\theta$. The intersection fraction is
$$
M=\frac{\pi-C_*-A_*u-B_*v}{2\pi},\quad
A_*=\arccos\frac{v-ut}{\sqrt{1-u^2}\sqrt{1-t^2}},\quad
B_*=\arccos\frac{u-vt}{\sqrt{1-v^2}\sqrt{1-t^2}},\quad
C_*=\arccos\frac{t-uv}{\sqrt{1-u^2}\sqrt{1-v^2}} .
$$
For crossing circles the three angles are those of the spherical triangle formed by the two axes and one crossing. Gauss–Bonnet on the lens gives area $2\pi-2C_*-2A_*u-2B_*v$ since the two boundary arcs have integrated geodesic curvatures $2A_*u,2B_*v$ and each corner turns through $C_*$. Clamping gives the usual cases as well. If $\theta\ge\alpha+\beta$ it gives zero. If $\theta\le|\alpha-\beta|$ it gives the smaller cap. When $\theta+\alpha+\beta\ge2\pi$ it gives $f(\alpha)+f(\beta)-1$. Thus $E=1-f(\alpha)-f(\beta)+M$.

Near singularities the calculation can instead use $1-\max(f(\alpha),f(\beta))$ above and
$$
\left[1-\max(f(\alpha),f(\beta))-
\min(f(\alpha),f(\beta),[\theta-|\alpha-\beta|]_+/(2\pi))\right]_+
$$
below. The latter follows by rotating the smaller cap, which is covered for the first $|\alpha-\beta|$ radians. In general rotating a cap of radius $\gamma$ through angle $\delta$ adds at most $\delta\sin\gamma/(2\pi)$ in surface fraction. Condition on the length of the projection onto the rotation plane. The azimuth is uniform, and the arc can change only for projections of length at least $|\cos\gamma|$, an event of probability $\sin\gamma$.

We also use this rotation argument on concentric shells. A ball of radius $Q$ seen at center distance $D\ge Q$ blocks at search radius $\rho\le\sqrt2 Q$ at most the cap with cosine $\rho/(2Q)$, by differentiation. With a common upper bound $M$ on the radii, the threshold $\rho/(2M)$ also works at $\rho\le M$ for all such balls. For $D\le M$ discard the nonnegative $D^2-Q^2$ in the numerator, and for $D\ge M$ enlarge the radius first. The fraction outside this enlarged cap is $1/2+\rho/(4M)$, whose integral against $3\rho^2d\rho$ out to $k$ equals
$$
V_0(k,M)=k^3(1/2+\kappa k/M),\qquad \kappa=3/16 .
$$

## Core and shell

For events 1 and 2, respectively take the common upper pair-ball radius $Q=L$ or $1$. Set
$$
H_0=U^3+2Q^3-I(U,Q,S)-I(Q,Q,R).
$$
For far event 0 set $H_0=1+R^3+J^3-I(1,R,S)-I(R,J,R)$. Enlarge the balls before applying the overlap formulas. The bounds omit only the overlap of the origin and $w$ balls outside the $v$ ball and use monotonicity of overlap in distance.

For near event 0 make equal knots $k_i$ from $b$ through $S$. At $k=k_i$ put $P=\max(R,k)$ and $T=1+a(k-b)$. Before taking suffix minima use
$$
H_i=1+2P^3-I(1,P,S)-I(P,P,R)
 +\frac{3(S^2-P^2)(T^2-1)}{4S}.
$$
The first four terms cover the void and all shell points with $\mu\le P$. A remaining shell candidate of level at most $k$ has radius $\tau\le T$ and $P<\mu<s_{\rm actual}$. The angular fraction of this annulus at either center is at most $(s_{\rm actual}^2-P^2)/(4\tau s_{\rm actual})$ when $P<s_{\rm actual}$, since the cosine is uniform. Doubling, using $S$ and integrating $3\tau^2d\tau$ gives the last term.

At a shell candidate of actual level $K$ the earlier candidates and void lie within the origin ball of radius $1+a(K-b_{\rm actual})$ and pair balls of radius $\max(r_{\rm actual},K)$. The search center is outside all three. For levels $K\ge k_i=k$ define
$$
t_-=\max(1,1+a(k-1+x/a)),\qquad
\alpha=G(t_-,\max(r,k),S),\qquad
\delta=\arccos(1-\min(1,R/k)^2/2).
$$
These bound the separations of the origin and $v$, and of $v$ and $w$, as seen at the candidate. The actual ratio of $K$ to the largest exclusion radius is at least $k/\max(T,P)$, since $K/(1+a(K-b_{\rm actual}))$ and $K/\max(r_{\rm actual},K)$ are nondecreasing. Rotate the common enlarged cap along these two arcs. This gives
$$
w_i=k^3\left[1/2-(\alpha+\delta)/(2\pi)+\kappa k/\max(T,P)\right]_+ .
$$
Take running maxima, since each bound holds for every subsequent slab.

## Outside candidates

Partition their radii into cells $[t,T]\subset[1,1+X/(1-a)]$. Put $h=b+(t-1)/a\le t$. At actual radius $\tau$ the candidate needs at least this search radius. Earlier candidates and the void are contained in the origin ball of radius $\tau$ and two pair balls of radii at most $Q$. The center avoids each actual ball, with both pair distances at least $q$. Use the following bounds.
$$
\begin{array}{c|cc}
 & q& Q\\\hline
0,\ s_{\rm actual}<1+x_{\rm actual} &s&S\\
0,\ s_{\rm actual}\ge1+x_{\rm actual} &j&R\\
1&l&L\\
2&1&1
\end{array}
$$
In the first row the whole shell is allowed in the earlier region. All four rows also have both pair distances at least $h$, because otherwise the fixed points would supply a neighbor.

Every candidate avoids the cap of width $\beta=A(1,t,h)$ about $e$, since search balls along a ray grow by inclusion. In events 1 and 2 it avoids at least width $\psi=\max(\beta,A(1,T,q))$ about $v=e$. For event 0 use
$$
\psi=\max\left(\min_{p=s,S} A(p,t,h),\ 
\begin{cases}
\arccos(T/(2s)) &\text{near},\\
\min_{p=s,S;\ w=t,T}A(p,w,r)&\text{far}.
\end{cases}\right)
$$
The first argument uses the same inclusion and an endpoint maximum of the cosine. For the second use the pair exclusion. A cosine-rule cosine achieves its maximum on a rectangle of adjacent lengths at a corner, by differentiation in each coordinate. Given a lower bound $\theta$ for the angle between $e$ and $v$ at the tag, use allowed fraction $E(\beta,\psi,\theta)$ in event 0 and $1-f(\psi)$ in the others.

### Ordering directions by distance from the pair

At each actual radius order candidate directions by increasing $\mu$. Let $z$ denote cumulative fraction of the **whole sphere**, counting candidates only. Set $d_0=\max(h,q)$. The directions with $d_0\le\mu<d$ have fraction at most $(d^2-d_0^2)/(2ts)$ by the two cosine annuli. Therefore at fraction $z$ a lower bound on both distances is given by $d^2=d_0^2+2tsz$.

Use a second lower bound. Let
$$
\psi_0=\min_{p=s,S;\ w=t,T}A(p,w,d_0),\qquad
F=z+f(\psi_0)-A(s,s,R)/(2\pi).
$$
Directions with $\mu<d$ lie in two caps of widths at most $G(s,t,d)$, with separation at most $A(s,s,R)$. Their union has fraction at most $f(G(s,t,d))+A(s,s,R)/(2\pi)$ by rotation. For $d\ge d_0$, the excluded cap of width $\psi_0$ at $v$ is inside this union and contains no candidates. Thus the actual quantile requires $f(G(s,t,d))\ge F$. For $F>0$ invert this condition by minimizing the squared opposite side given angle cosine at most $1-2F$. With $p=\max(s,t)$ and $q'=\max(\min(s,t),p(1-2F))$, take the maximum of the preceding lower bound on $d^2$ and
$$
(p-q')^2+4p q' F .
$$
These statements apply wherever there are candidates at the indicated quantile. Empty positions in an upper sum need no geometric bound.

### Volume at the ordered directions

For each lower distance $d$ set
$$
M=\max(T,Q),\quad D=\max(Q,d),\quad g=\min(h,[d-Q]_+),\quad
L_*=h^3-g^3,\quad
\alpha=G(t,d,S),\quad \delta=A(d,d,R).
$$
Start with $V_0=V_0(h,T)$ for the search outside the origin ball. On each shell $\rho\le h$ both pair caps are bounded by the common cap for radius $Q$ at distance $D$. Indeed the actual distances are at least $d\ge h$. For distances above $Q$, enlarge to radius $Q$ and differentiate the cosine. For smaller distances discard the nonnegative difference of squares of center distance and actual radius. The pair caps are absent up through $g$.

One available volume is
$$
V_1=V_0-I(h,Q,D)-\min(I(h,Q,D),L_*\delta/(2\pi)).
$$
Rotate the common pair cap or simply count it twice. A second bound uses
$$
e_*=\left[\frac{D^2-Q^2}{2hD}-\frac h2[1/M-1/D]_+\right]_+ ,
$$
$$
V_2=V_0-L_*[\alpha+\delta-e_*]_+\frac{Q}{2\pi D}
-\kappa(h^4-g^4)(1/T-1/M).
$$
For the latter bound enlarge the origin cap to cosine $\rho/(2M)$ only on the part above $g$, accounting for the last term. The pair cap has angular radius at least $e_*$ **smaller** than this enlarged cap. In fact its cosine exceeds the common origin threshold by
$$
(D^2-Q^2)/(2\rho D)+\rho(1/D-1/M)/2\ge e_* .
$$
Nonnegativity follows from the common-radius bound and $\rho\le h\le D$. Use that the magnitude of the derivative of inverse cosine is at least one. Rotate the smaller cap from the origin direction through the direction of $v$ and then to $w$. The first $e_*$ radians of path add nothing and its sine factor is at most $Q/D$. This proves $V_2$. When $d\ge Q+h$ simply use $V_0$.

Divide $[0,1-f(\psi)]$ into equal bins. Evaluate the distance at the first fraction in each bin and take the running maximum of $0,V_1,V_2$. The bounds remain valid for all later fractions. Fill bins from the beginning up to the allowed fraction, since $f_{p+1}(H+V,W)$ decreases in $V$. Multiply by $[T^3-\max(t,u)^3]_+$, the normalized volume of the radial cell. This gives the required upper sum over $C$.

## Direction integrals and witness volumes

The remaining angular variables come from ordinary uniform directions. In each formula use the best lower score up to the current level $y$. Multiply its increase from the previous best, starting at zero, by the lower fraction of directions passing the tests at this level. The actual tests are nested in $y$, so for each direction the integral dominates the resulting sum. The witnessing subsets used to prove each score need not be nested.

### Events 0 and 2

Call the point needing the witness $p$, equal to $e$ or $q$ respectively. Its radius lies in $[u,U]$. Write
$$
k=b+(u-1)/a,\qquad
(R_v,R_w)=
\begin{cases}
(R,R)&\text{near event 0},\\
(R,J)&\text{far event 0},\\
(1,1)&\text{event 2}.
\end{cases}
$$
In each case $k\le R_w\le R_v$. Regard $v$ as fixed and first orient $p$ about the origin. Its polar cosine relative to $v$ is uniform on $[-1,1]$. Keep the part up to
$$
C_*=\min_{p'=s,S;\ w=u,U}\cos A(p',w,R_v).
$$
This suffices for $|p-v|\ge R_v$ since either $|v|$ or $|p|$ is 1 and the other is at least 1, so the cosine increases with the variable length. Split the retained part into equal bins in decreasing order. In a bin with largest cosine $C$ use
$$
d=\max(R_v,\sqrt{\max(0,s-U,u-S)^2+2su(1-C)})\ \le |p-v|.
$$
For the outside candidate bound in event 0 split the retained part also into four equal groups and take $\theta$ to be the inverse cosine of the largest cosine in the group containing $C$. The entire bin satisfies this lower bound, even if it straddles a group boundary.

Now orient $w$ about $v$. Require its radial condition and $|w-p|\ge R_w+y$ for $0\le y\le k$. The first excluded cap has width at most $\arccos(r/(2S))$ in event 0 or $A(1,r,D)$ in event 2. In the latter case the cosine increases with the pair length since $D\ge1$. The second cap has width at most
$$
A(d,\min(R,\max(r,\sqrt{[d^2-(R_w+y)^2]_+})),R_w+y)
$$
by $d\ge R$. The separation is at most $G(s,d,U)$. When $d\ge s$ the clamped version with second side in $[s,S]$ improves it. Use $E$ at these upper bounds, then average the resulting scores over the retained bins with weight $(1+C_*)/2$ divided by bin count.

The search for a witness is the full radius-$k$ ball outside the prescribed void. Put
$$
g=\min(k,[d-R_v]_+,y),\qquad \alpha=G(u,d,S),\qquad
\delta=G(d,R_w+y,R),\qquad M=\max(U,R_v).
$$
The pair balls cannot block the part through radius $g$. Using the common caps and rotating by the indicated angles gives
$$
W_1=k^3/2-(\alpha+\delta)(k^3-g^3)/(2\pi)
 +\kappa(g^4/U+(k^4-g^4)/M).
$$
For a second bound put $I_*=I(k,R_v,R_v+g)$ and use
$$
W_2=k^3-I(k,U,U)-
\min\left(I(k,R_v,d)+I(k,R_w,R_w+y),\
 I_*+\min(I_*,\delta(k^3-g^3)/(2\pi))\right).
$$
The first pair term simply subtracts both overlaps. For the other, enlarge both pair caps on each shell $\rho>g$ to that for radius $R_v$ at distance $R_v+g$. Indeed the corresponding threshold $g/\rho+(\rho^2-g^2)/(2\rho(R_v+g))$ decreases with $R_v$, and increasing the distance at fixed radius decreases each cap here. Apply rotation. Take $W=\max(0,W_1,W_2)$.

### Event 1

First choose the shape of the triangle $v,w,q$. On either sphere for $q$ about its nearer endpoint, use the polar cosine relative to the other endpoint. Keep cosines up to $r/(2L)$, ensuring $q$ is outside the other ball. Split the retained part into equal bins. For a bin $[C_-,C_+]$ put
$$
z'=\max(r,\min(R,l C_+)),\qquad
d=\max(l,\sqrt{l^2+(z')^2-2lz'C_+}).
$$
This bounds the distance from $q$ to the other endpoint below. The displayed quadratic minimum follows by first optimizing the pair length in $[r,R]$ and then using the smallest possible sphere radius $l$. The minimized quadratic is nondecreasing there because $l\ge r$.

By rotation invariance orient the tag uniformly at distance 1 about $v$ after fixing the shape. Require the radial condition for $w$ and $|q|\ge1+y$. The first excluded cap has width at most $A(1,r,D)$ as before. If $v$ is nearer to $q$, the second width is at most $A(1,l,1+y)$ and separation at most $\arccos C_-$. If $w$ is nearer, the second width is at most $A(1,d,1+y)$ and separation at most
$$
A(d,\min(R,\max(r,\sqrt{[d^2-L^2]_+})),L).
$$
Here $1+y\ge1$ gives monotonicity of the width and $R\le L$ justifies the clamped separation. Sum $E$ for the two choices of nearer endpoint. The bin weight is $(1+r/(2L))/2$ divided by bin count.

For the witness put
$$
K=\max(l,\min(2l-R,7l/5)),\qquad
k_1=\min(l,\max(b,(ab+y)/(1+a))),\qquad
k_2=\min(K,b+y/a).
$$
Both search radii are at most the allowed $2L_{\rm actual}-r_{\rm actual}$, at most $7l/5$ and at most $h_{|q|}$. In the first search any companion outside the actual void suffices. Indeed for separation $\rho>b$ it has radius at least $1+y-\rho\ge1+a(\rho-b)$. In the second search impose the extra radial condition $|p|\ge1+a[\rho-b]_+$ on the companion $p$. This ensures its own ordinary test. When $b+y/a\ge L$, the point $q$ already passes via a pair endpoint. In that case also try the full radius $K$ with this same companion condition.

Let $\alpha=G(1+y,l,1)$, $\delta=G(l,d,R)$ and $g=\min(y,k_1)$. For $k=k_1,k_2$ use respectively $M=1,1+a(k_2-b)$. The angle to $v$ from the tag direction at $q$ is at most $\alpha$ in both orientations. The angle to the other endpoint from $v$ is at most $\delta$. The origin exclusion is absent through radius $g$ by the preceding radial inequality. The common cap estimate, using $M\le1+y$ and $k\le7l/5<\sqrt2 l$, gives
$$
W_{\rm rot}(k)=k^3/2-\delta k^3/(2\pi)-\alpha(k^3-g^3)/(2\pi)
+\kappa(g^4/L+(k^4-g^4)/M).
$$

For a separate estimate, an upper bound on the loss from the pair is
$$
I(k,L,L)+\min(I(k,L,\max(L,d)),\delta k^3/(2\pi)).
$$
The two caps are bounded by that of radius and distance $L$ since $\rho\le7l/5$. If the other center distance is bounded below by $d>L$, use the smaller cap at distance $d$, by the same cosine derivative. Rotate for the alternative bound.

For $k=k_1$ subtract also $I(k,1,1+y)$ as the origin loss. For $k=k_2$ and the optional $k=K$ use five equal subintervals $[\rho_-,\rho_+]$ from $b$ to $k$. The origin loss is at most
$$
I(b,1,1+y)+
\sum_{[\rho_-,\rho_+]}\left(I(\rho_+,M_+,1+y)-I(\rho_-,M_+,1+y)\right),
\qquad M_+=1+a(\rho_+-b).
$$
Enlarge the exclusion radius separately on each shell. Its cap decreases with center distance because $\rho^2\le(7l/5)^2<2\le(1+y)^2+M_+^2$, even if the enlarged exclusion contains the search center. Take $W$ as the maximum of zero, the rotation bounds, and $k^3$ less the two losses for each permitted search.

## Arithmetic and reproduction

Use a C++20 compiler supporting signed 128-bit integers, with assertions enabled. No external numerical libraries are required. The program accepts nine positive integers and optionally one event number. They specify in order

1. Equal layer count on $[0,B]$.
2. Count $p'$ for the $z$ grid on $[0,1-a]$. Use $2p'$ more cells on $[1-a,1]$ with relative knots $i(i+2p')/(8p'^2)$.
3. Count $m'$ for radial cells of outside candidates. Their relative knots on $[1,1+X/(1-a)]$ are $i(i+m')/(2m'^2)$.
4. Number of equal bins for the ordered angular fractions of outside candidates.
5. Equal intervals for $y$ from zero to $k$ in events 0 and 2, or to $b$ in event 1. In event 1 add three equally spaced knots beyond $b$ ending at $b+(1+a)(l-b)$, and also $a(L-b)$. Sort all those event 1 levels by lower endpoint and round them down before use.
6. Number of equal retained polar bins for the insertions.
7. Equal $\eta$ subdivisions in event 0.
8. Equal $\eta$ subdivisions in each of events 1 and 2.
9. Equal shell slabs in near event 0.

The witness interpolation uses nine equal subintervals from zero to $V_0(k,1)$ in events 0 and 2. In event 1 use knots $(i/24)^2$ for $0\le i\le24$. Round knots down. These choices affect only tightness.

**Integer enclosures.** The scale is $U_*=2^{44}$. Addition, multiplication and division enclose every interval outward at that scale. Products of two signed 64-bit endpoints use signed 128-bit arithmetic. Right shifts of signed products round down in C++20 and negation gives upper rounding. The endpoint magnitude check $2^{61}$ allows sums and differences of two endpoints before testing the result. Constants forming grid indices use the input bound 1024. The running total keeps both factors of $U_*$ and is checked below $U_*^2$ after each addition. The last decimal conversion is long division.

The only uses of floating point in the arithmetic are to guess square roots, reciprocal cube roots and angle indices. Every bracket is checked by integers. Square roots use the defining neighboring-square inequalities. The cosine table uses arguments $i/65536$ through a lower bound on $\pi$, with the Taylor polynomial through degree 32 and one extra dyadic unit either way since $4^{34}/34!<1/U_*$. The constants
$$
3.141592653589793<\pi<3.141592653589794
$$
follow, for example, from $\pi=16\arctan(1/5)-4\arctan(1/239)$ with 16 alternating terms at each argument and the next-term bounds. For inverse cosine, move the guessed lower index down until its cosine lower endpoint exceeds the supplied upper endpoint, using zero if necessary. Move the upper index up to the reverse test or use the upper bound on $\pi$. Forward cosine uses adjacent outer grid points and monotonicity. The spherical intersection can revert to $[0,1]$ when the product of the three sine lower bounds is too small.

The table for $t^{-13/3}$ uses knots spaced by $1/4096$. At each knot $t$, certify endpoints $v$ for $t^{-1/3}$ by checking $tv^3$ against one with outward rounding. Divide twice by $t^2$. By convexity the chord on the current cell bounds the function above. Either neighboring chord extended into the cell bounds it below. Multiplication by $t$ gives the other required power. In the outside-candidate sum the difference $f_{13/3}(h,W)$ decreases in $h$, so use the lower endpoint of $H+V$ for both powers and round the difference up. The angular groups share identical volume knots and reuse those differences. Other sums use ordinary interval operations.

For the final exponential take a lower exponent $z$, capped above at 1, and use $[1+z/2^{18}]_+^{2^{18}}$ rounded down at each step. Terms may be discarded for a nonpositive lower mean or very negative exponent. All score increases use the actual rounded lower scores. The output floors each sum at scale $10^{17}$.

~~~sh
g++ -O3 -std=c++20 spatial.cpp -o spatial
./spatial 112 36 96 12 11 24 8 4 16
~~~
