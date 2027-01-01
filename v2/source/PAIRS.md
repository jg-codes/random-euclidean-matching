# More vertex price from mutual nearest pairs

The calculation adds three disjoint terms to the layer bound in ENDPOINT.md. They use the original prices as a baseline. Each number in the table is in **layer units** and receives the factor $m_d$. The full triple estimate in TRIANGLE.md can still be counted once. The proof uses its sweep inequality and the same parameters.

## Finite price and transfer

Keep a single-linkage triple with shortest edge $r$ and middle edge $L$ only if the third point $z$ has no outsider within
$$
J(L,r)=\min((1+a)L-ar,2cL).
$$
Call these triples active. This restriction loses none of the integral of TRIANGLE.md. At every counted positive layer its core already excludes that ball at $z$.

Let $P$ consist of the vertices of mutual nearest pairs outside all active triples. With $D=|u-v|$, raise the price at $u$ to
$$
\widehat y_u=\min\left(c r_u,\min_{v\ne u}
\begin{cases}
D-r_v/2&v\in P,\\
(a r_u+D-a r_v)/2&v\notin P.
\end{cases}\right)
$$
The first test is at least the second since $a r_u+(1-a)r_v\le D$. Both vertices of a mutual pair still have price exactly half their distance. Thus each edge pointing to $P$ pays both endpoint prices. On the other edges the sum of the two ordinary tests gives feasibility. On every active triple the nearest-neighbor test toward its shortest pair remains the ordinary one, and so does every outsider's test toward any vertex of the triple. The cap remains unchanged. This gives all the inequalities on vertex prices required in TRIANGLE.md, including the internal slack bound. Its deterministic proof now uses $\widehat y$ throughout and only the active triples.

For a mutual pair $v,w$ of length $r$, let $q$ be its nearest outsider, at distance $L$ from the pair. Any selected triple containing either endpoint must be $\{v,w,q\}$, by connected-component nesting, or directly from the strict distance inequalities. Thus a fourth point within $J(L,r)$ of $q$ suffices for $v,w\in P$, even if the triple would pass the single-linkage test. Ties in the random point set occur with probability zero.

The local transfer of DUAL.md continues to hold. A price test at distance $D$ gives at least $(1-a)D/2$, so when the nearest distance is bounded we only need tests out to a bounded radius. To decide membership in $P$ for such a test, the tagged point itself bounds the inspected pair's first outsider distance by $D$ unless the tag is its partner, in which case both tests agree. The additional search uses $J(L,r)\le2L$. For retained triple scores use the same search argument and the unchanged cap. These are bounded local calculations after truncation.

## Three events

Use the weighted tagged law of ENDPOINT.md, with the origin as tag, nearest distance one, and nearest point $e$. For $1/2<a<1$ and $0<x<B=2c-1<a$, put
$$
b=1-x/a,\qquad h_t=b+(t-1)/a,\qquad m=1+x/(1-a).
$$
A point at radius $t$ passes the ordinary test for the layer $(1+x)/2$ when it has a neighbor within $h_t$, automatically true for $t\ge m$. A member of $P$ instead needs a neighbor within $2t-1-x$. We use the latter only for a specified mutual pair $v,w$ of length $r$. In every event all points outside that pair pass the ordinary test. The neighborhoods below are open, and equalities at integration boundaries have no effect.

Write
$$
K(A,L)=B(0,A)\cup B(v,L)\cup B(w,L),\qquad
\mu(p)=\min(|p-v|,|p-w|).
$$
Voids exclude only the residual Poisson process after the given insertions. The unit ball at the origin is already void under the tagged law.

**0. The pair does not contain $e$.** Insert $v$ at radius $s\in(1,m)$ and $w$ at distance
$$
h_s<r<\min(s,2s-1-x),\qquad |w|\ge s.
$$
Require $\mu(e)\ge r$, a void in $K(1,r)$ and an ordinary witness for $e$ within $b$. Every residual point $p$ with $\mu(p)<s$ must have a neighbor other than $v,w$ strictly within $\mu(p)$, as well as passing its ordinary test. Then $v,w$ are mutual. If the nearest outsider is the tag, its neighbor $e$ is closer than $s$. If it is $e$, its witness is closer than $r$. Any other first outsider has the required closer neighbor by construction. Thus the pair belongs to $P$. The radius ordering gives both revised tests, and $v$ fails its ordinary test.

**1. The first outsider is not the tag.** Set $v=e$. Insert $w$ at distance $b<r<1-x$ from $e$, with
$$
|w|\ge1+a(r-b).
$$
Insert $q$ at distance $r<L<1$ from the pair. Integrate over each of the two spheres of radius $L$ outside the other ball and outside the unit ball at the origin. Require a void in $K(1,L)$. Require a residual companion within $J(L,r)$ of $q$ which also makes both $q$ and the companion pass their ordinary tests. This makes $q$ the first outsider and rules out the active triple. Here $e$ fails its ordinary test and passes the revised test. The displayed condition on $w$ guarantees its ordinary test.

**2. The tag is the first outsider.** Again take $v=e$ and the same conditions on $w$. Insert the nearest remaining point $q$ to the tag at radius
$$
1<U<1+a(1-r)=J(1,r).
$$
The equality holds because $r>b$ and $x<B$. Require $\mu(q)\ge1$ and a void in $K(U,1)$. Now the tag is the pair's first outsider, and $q$ rules out the active triple. Require an ordinary witness for $q$ within $h_U\le1$ outside $K(U,1)$. Since the witness has radius at least $U$, it passes its own ordinary test.

In event 0 the only ordinary failures are among the indicated pair and $v$ is the closest failure. Its unique nearest neighbor identifies $w$. In the other two events $e$ fails and again identifies $w$ uniquely. The location of the first outsider distinguishes the two events, and each additional inserted point is unique. Hence the insertion integrals have no multiplicity factor. The events prove a positive price increment by the layer identity, without subtracting lower bounds or assuming independence from any existing contribution.

## Sweeping the residual process

All volumes and integration elements $dp$ here are divided by unit ball volume. Write $\lambda$ for the scaled Poisson intensity in these units. The initial density for $\lambda$ under the nearest-distance weighting is gamma with shape $1+1/d$ and rate one. There are two further insertions in each event. Use
$$
p_0=3+1/d,\qquad f_p(H,W)=H^{-p}-(H+W)^{-p}.
$$

In events 1 and 2, outside the void let the candidate set consist of points $p$ at radius $t<m$ whose ordinary test is not already guaranteed by a fixed point. They require a residual neighbor within $h_t$. In event 0 impose this same condition outside $K(1,s)$. In the shell $K(1,s)\setminus K(1,r)$ use the neighbor threshold $\min(h_t,\mu(p))$, with no test when $e$ already supplies such a neighbor. This works even for $t\ge m$. In every event, the witness regions described below contain no candidates. Occupation of such a region improves or preserves the success of all candidate tests. Indeed, fixing the configuration outside the region, adding any points in it only supplies more possible neighbors. Thus requiring occupation multiplies a lower probability by at least $1-e^{-\lambda W}$ for a witness volume lower bound $W$.

Apply the sweep inequality (1) of TRIANGLE.md to the candidates ordered by their thresholds. The same proof applies to an arbitrary bounded candidate set with bounded thresholds and null level sets. In its notation, the initially removed set is the void, enlarged at each stage by earlier candidate locations. Here the level sets lie on finitely many spheres, so the mass of the largest increment tends to zero by continuity on a compact interval. At each candidate the available volume is the part of its search ball outside the void and the earlier candidates.

Use an upper bound $H$ on the volume of $K(1,s)$ in event 0 or the actual prescribed void in events 1 and 2, **including** the unit ball at the tag. The original gamma density supplies the unit term. For event 0 let $\Delta$ be a lower bound on the shell volume and $F$ a uniform lower bound on available volume there. Use $\Delta=0$ in the other events. In event 0 this replaces the shell's full void cost by the sweep cost. The saving is at least $\lambda\Delta(1-e^{-\lambda F})$, since only some points of the shell require tests. If $V(p)$ bounds available volume below at each remaining candidate in $C$, the integrated factor is at least
$$
\frac1{\Gamma(p_0)}
\int_0^\infty \lambda^{p_0-1}e^{-\lambda H}(1-e^{-\lambda W})
\exp\left\{\lambda\Delta(1-e^{-\lambda F})
-\lambda\int_C e^{-\lambda V(p)}\,dp\right\}d\lambda .
$$
Normalize the measure before the final exponential. Jensen's inequality gives the lower score
$$
u\,\exp\left(\frac{p_0}{u}
\left\{\Delta[f_{p_0+1}(H,W)-f_{p_0+1}(H+F,W)]
-\int_C f_{p_0+1}(H+V(p),W)\,dp\right\}\right),\qquad u=f_{p_0}(H,W).
$$
Use zero when no positive witness volume has been certified. The bounds on $H,W,\Delta,F$ were all applied **before** normalization. The remaining candidate integral is bounded above.

## Elementary geometry for the lower sum

We specify the bounds used in pairs.py. Lowercase and uppercase letters now indicate cell endpoints. Actual pair length lies in $[r,R]$, $|v|$ in $[s,S]$, and $|w|\ge|v|$. The two equal balls of the volume used for $H$ have radius in $[l,L]$, and the origin ball has radius in $[u,U]$. These ranges are
$$
\begin{array}{c|ccc}
 & [s,S] &[l,L]&[u,U]\\ \hline
0& \text{radius of }v &[s,S]&1\\
1&1&\text{first outsider distance}&1\\
2&1&1&\text{radius of }q
\end{array}
$$
With $I(A,B,D)$ the normalized overlap of balls of radii $A,B$ at distance $D$, take
$$
H=U^d+2L^d-I(U,L,S)-I(L,L,R).
$$
Enlarge the balls first, omit the overlap of the origin and $w$ outside the ball at $v$, and use monotonicity of overlap in distance.

Let $f(\theta)$ be the angular fraction of a cap of radius $\theta$, equal to $\theta/\pi$ or $(1-\cos\theta)/2$ in dimensions two and three. Use
$$
A(P,Q,D)=\arccos\left(\frac{P^2+Q^2-D^2}{2PQ}\right),\qquad
G(P,Q,D)=A(P',Q',D)
$$
with clamped cosines, $P'=\max(P,Q)$ and $Q'=\max(\min(P,Q),\sqrt{[P'^2-D^2]_+})$. Then $G$ is an upper angle for adjacent sides bounded below by $P,Q$ and opposite side at most $D$. For fixed longer lower bound $P'$ minimize the cosine in the other side by differentiation. Both resulting branches increase as the first side increases above $P'$. In pairs.py the two functions are named width and angle respectively.

Two caps of widths $\alpha\ge\beta$ with centers at angular separation at most $\delta$ have union fraction at most
$$
f(\alpha)+\min\left(f(\beta),\frac{[\delta+\beta-\alpha]_+}{2\pi}\right).
$$
Rotate the smaller through $\alpha-\beta$ before any possible added volume. The remaining cost follows from the rotation argument of TRIANGLE.md, valid also for caps larger than hemispheres by complementation.

A ball of radius $Q$ seen at center distance $D\ge Q$ blocks on a shell of radius $\rho\le\sqrt2 Q$ at most the cap with cosine $\rho/(2Q)$. Differentiate the cosine in $D$. With a common upper radius $M$ and $\rho\le M$ the weaker threshold $\rho/(2M)$ also follows for all ball radii up to $M$, by increasing the radius to $M$ if $D>M$ and discarding the nonnegative $D^2-Q^2$ otherwise. Thus the volume of a radius $k$ search ball left after three such exclusions is bounded below by
$$
k^d\left[\frac12-\frac{\alpha+\delta}{2\pi}+\kappa_d\frac{k}{M}\right],\qquad
\kappa_2=\frac1{3\pi},\quad\kappa_3=\frac3{16},
$$
where $\alpha,\delta$ bound the angular separations from the origin to $v$ and from $v$ to $w$, as seen at the search center. Rotate the common cap along these two arcs and integrate the shell fractions. In the plane use $\arcsin t\ge t$. The bound also applies if $k>M$ whenever the stronger per-ball condition holds.

### Witness sets

Write $b=1-X/a$ for the smaller witness radius on $[x,X]$. At a set of nested direction levels $y\ge0$ use the following volumes.

In events 0 and 2 the search center is $e$ or $q$ respectively, on the actual origin sphere. The search radius $k$ is $b$ or $b+(u-1)/a$. Put $B_*=R$ or $1$, the upper radius of the two actual pair void balls. Require distances at least $B_*+y$ from both pair centers. Use $0\le y\le k$. The entire search ball outside the void is available. Take
$$
\alpha=G(1,B_*+y,S),\qquad
\delta=A(B_*+y,B_*+y,R),\qquad M=\max(U,B_*).
$$
Apply the three-ball bound. Up to radius $y$ the pair cannot block any direction, so add back $(\alpha+\delta)y^d/(2\pi)+\kappa_d y^{d+1}(1/U-1/M)$. Another lower bound, used by taking the maximum, is
$$
k^d-I(k,U,U)-J-\min\{J,\delta(k^d-y^d)/(2\pi)\},
\qquad J=I(k,B_*,B_*+y).
$$
Indeed, the origin exclusion grows by inclusion along a fixed ray as its radius and distance grow together. For the other two balls use the common cap at each shell given by radius $B_*$ and distance $B_*+y$, then rotate through $\delta$. Here $k\le B_*$. In event 0 a witness in the extra shell $K(1,s)\setminus K(1,r)$ has $e$ closer than its distance to the pair, as required.

In event 1 require $|q|\ge1+y$. Put
$$
K=\max\{l,\min((1+a)l-aR,(1+B)l,7l/5)\},\qquad
k_1=\min(l,\max(b,(ab+y)/(1+a))),\qquad
k_2=\min(K,b+y/a).
$$
Both search radii are at most the required $J$ at the actual first outsider distance, at most $7l/5$, and at most $h_{|q|}$. In the first search any companion outside the actual void works. Indeed, at distance $\rho\le k_1$ from $q$ the companion either has $\rho\le b$ or has radius at least $1+y-\rho\ge1+a(\rho-b)$. In the second search impose the extra requirement of radius at least $1+a[\rho-b]_+$. This guarantees its ordinary test as well.

Use $M=1$ for $k_1$ and $M=1+a(k_2-b)$ for $k_2$. This bounds the possibly enlarged origin exclusion on every shell, and $1+y\ge M$. Take $\alpha=G(1+y,l,1)$, $\delta=A(l,l,R)$. In either case apply the three-ball bound with $k=k_i$. Up through radius $j=\min(y,k_1)$ the origin exclusion is absent, so add back $\alpha j^d/(2\pi)+\kappa_d j^{d+1}(1/L-1/M)$. As a second bound take
$$
k^d-I(k,M,1+y)-J_*-\min(J_*,\delta k^d/(2\pi)),\qquad J_*=I(k,L,L).
$$
The common pair cap at radius $\rho$ is bounded by the cap for distance and radius $L$, since $\rho\le 7l/5<\sqrt2 l$. Take the best bound and zero. These are volumes of sufficient witness subsets. For fixed directions the sweep bound applies with any one such subset.

### Direction measures

To generate $w$ take polar angle $\lambda$ about the ray from $v$ to the tag, measured at $v$. In event 0 retain $\cos\lambda\le r/(2S)$. This ensures $|w|\ge|v|$. In events 1 and 2 let $D$ bound $1+a(r_{\rm actual}-b_{\rm actual})$ above on the cell. Retain $\cos\lambda\le(1+r^2-D^2)/(2r)$, using that this threshold increases with pair length. Partition this retained angular probability into equal bins. On a bin $[\lambda_0,\lambda_1]$ use
$$
M_w=\max\{s,\sqrt{[s-R]_+^2+2sr(1-\cos\lambda_0)}\}\le |w|.
$$

In event 0, after fixing the pair, treat $e$ as uniform by rotation. In event 2 take the direction of $q$ from the tag. The excluded caps for the two distance tests at level $y$ have widths at most $G(s,u,B_*+y)$ and $G(M_w,u,B_*+y)$. Use the union upper bound with separation $G(s,M_w,R)$. In event 1 take the direction of $q$ on each of its two possible spheres. The cap due to the other pair center has width at most $\arccos(r/(2L))$. The origin exclusion at level $y$ has width at most $G(1,l,1+y)$ on the first or $G(M_w,l,1+y)$ on the second. Use separations $\lambda_1$ or $G(M_w,r,1)$ respectively. Take nonnegative parts of one minus each union bound, adding the two contributions in event 1.

Integrate these fractions over the retained bins to get $E_y$. If $g_y$ is the score at level $y$, multiply the **increase** in the running maximum of $g_y$ by $E_y$ and sum, starting at zero. This uses the nesting of the actual direction tests. For any direction the integrated probability of the same sufficient event dominates every applicable lower score. No nesting of different witness regions is needed.

### Competitors outside the pair shell

For $[t,T]\subset[1,1+X/(1-a)]$ put $h=b+(t-1)/a$. Only radii above $u$ are needed. A candidate at radius $t'$ has threshold $h_{t'}\ge h$. The earlier candidates and the void are contained in the union of the origin ball of radius $t'$ and the two pair balls of actual radius in $[l,L]$. This follows from ordering by threshold, including all of the extra pair shell in event 0. Put $\beta=A(1,t,h)$. Any candidate avoids the angular cap of width $\beta$ due to $e$, since its search ball grows by inclusion along each ray.

In events 1 and 2 it avoids at least width $\psi=\max(\beta,A(1,T,l))$ around $v=e$. In event 0 the excluded width about $v$ is at least the inverse cosine of
$$
\min\left(\frac{T}{2s},\max_{q\in\{s,S\}}\frac{q^2+t^2-h^2}{2qt}\right).
$$
The first argument uses the pair void radius equal to $|v|$. The second uses inclusion along a ray in $t'$ and the endpoint maximum in $q$. Write $\psi$ for that inverse cosine. In event 0 the angle between $e$ and $v$ is at least $\theta=A(1,S,R+y)$ by the distance restriction and $|v|\ge1$.

The allowed fraction in events 1 and 2 is at most $1-f(\psi)$. For event 0 in the plane use
$$
1-\frac{\beta+\psi+\min(\beta+\psi,\max(\theta,|\beta-\psi|))}{2\pi}
$$
by intersecting two arcs. In space put $F=f(\beta), G_*=f(\psi)$. Use
$$
1-F-G_*+\min\left(F,G_*,\tfrac12[1-\theta/(\beta+\psi)]_+(F+G_*)\right).
$$
Indeed, both widths are at most $\pi/2$. Project onto the plane of the two directions and condition on projected radius. The nonempty arcs have widths at most $\beta,\psi$. Their intersection length is at most their summed half-widths times $[1-\theta/(\beta+\psi)]_+$. Averaging proves the formula. When the denominator vanishes use one.

Partition the polar fraction from $f(\psi)$ to one about $v$ into equal bins, with $\phi$ the lower polar angle in each. Let
$$
\begin{aligned}
D_v&=\max\{l,h,\sqrt{\max(0,s-T,t-S)^2+2st(1-\cos\phi)}\},\\
D_w&=\max\{l,h,D_v-R,\sqrt{[s-T]_+^2+2st(1-\cos[\phi-A(s,s,R)]_+)}\}.
\end{aligned}
$$
These are lower distances from the candidate by the cosine rule and $|w|\ge|v|$. The first bin simply uses $D_v=D_w=\max(l,h)$. Bound $V(p)$ below by the three-ball formula at radius $h$ with $M=\max(T,L)$, $\alpha=G(t,D_v,S)$ and $\delta=G(D_v,D_w,R)$. Take zero and the running maximum of these bounds. Each remains valid for all subsequent polar bins. Fill the earliest bins first up to the allowed fraction above, since $f_{p_0+1}(H+V,W)$ decreases in $V$. Multiply by $[T^d-\max(t,u)^d]_+$, the normalized radial volume. This bounds the remaining candidate integral from above.

### The shell in event 0

If $s>R$ use
$$
\Delta=2\left[(s^d-R^d)(1-f(\arccos(r/(2s))))-I(1,s,s)+I(1,R,s)\right]_+ .
$$
Grow both pair balls from radius $R$ to $s$. At each radius each new surface loses at most the indicated fraction to the other ball. The part inside the origin ball costs at most $I(1,s,s)-I(1,R,s)$ per center, since the blocked fraction on every such sphere decreases with the center distance beyond $s$. If $s\le R$ take zero.

For a shell candidate with threshold $k=\min(h_{t'},\mu(p))$, the void and earlier points lie within the origin ball of radius $1+a(k-b_{\rm actual})$ and pair balls of radius $\max(r_{\rm actual},k)$. The candidate lies outside all three. Its threshold is at least $b_{\rm actual}$, and the origin radius is at least $k$ since $k\le |v|\le m$. The ratio of $k$ to the largest radius is at least $b/\max(1,R)$ by monotonicity. The angles are bounded by $G(1,r,S)$ and $\pi/3$. Thus take
$$
F=b^d\left[\tfrac13-G(1,r,S)/(2\pi)+\kappa_d b/\max(1,R)\right]_+ .
$$

## Integration and arithmetic

For two additional ordered insertions the gamma ratio and directional measures give $(d+1)(2d+1)$ times the radial powers. Write the actual continuous variables below without cell subscripts.

* Event 0 uses $s=1+xz/(1-a)$, $0<z<1$. Integrate $r$ by linear interpolation on $[h_s,\min(s,2s-1-x)]$. The Jacobian of the two radial changes is $x^2\min(1-z,1-a+(2a-1)z/(1-a))/(a(1-a))$.
* Events 1 and 2 use $L=1-x(1-z)/a$, $0<z<1$, and $b<r<\min(1-x,L)$. In event 1 this is the actual first outsider distance. In event 2 use $U=1+a(1-L)=1+x(1-z)$ as actual radius. The Jacobians after linear interpolation in $r$ are $x^2\min(z,1-a)/a^2$ and $x^2\min(z,1-a)/a$, respectively. Both give $D=1+X\min(z_{\rm hi},1-a)$ in the angular calculation.

The Jacobians are integrated exactly. Use the lower endpoints for the powers $s^{d-1},L^{d-1},U^{d-1}$, respectively. For $r^{d-1}$ interpolate the lower bounds on the two ends of the interval and integrate that polynomial exactly. Endpoints in event 0 are increasing in $z$ and affine in $x$ for fixed $z$. In the other events they decrease in $x$ and do not decrease in $z$. This gives the cell bounds and the analogous interpolation for upper radii.

In pairs.py the input is dimension, percentages for $a,B$, and grid sizes $n,p,m,k,l,j,g$. Use $n$ equal layer intervals. Split $z$ at $1-a$ with $p$ uniform cells on the left and $2p$ cells on the right, using knots $i(i+2p)/(8p^2)$ in right interval coordinates. Partition the interpolation parameter for $r$ into $g$ equal pieces in event 0 only. Use $m$ radial cells for competitors, at knots $i(i+m)/(2m^2)$ in normalized coordinates, and $k$ polar bins. Use $l$ uniform intervals from zero to the smaller search radius $b$ in events 0 and 1, and to $b+(u-1)/a$ in event 2. In event 1 include two more equally spaced levels ending at $b+(1+a)(l_{\rm radius}-b)$, where $l_{\rm radius}$ is the lower first-outsider distance. The angular calculation for $w$ uses $j$ bins.

Arb real balls at 96 bits enclose all quantities. Square roots used only for lower bounds on distances may use the nonnegative part of the lower endpoint. Intersect inverse cosine arguments with the clamped range, using both endpoints near tangencies. Ball intersections use the two caps of ENDPOINT.md with their exact normalized fractions. The height is rounded down for an upper bound, upward for a lower bound. Geometric bounds precede Jensen's inequality. The final printed integers floor the lower endpoints at scale $10^{17}$.

## Reproduction

Run these commands with python-flint 0.9.0. In each output, divide the integer after “lower” by $10^{17}$. The columns give the resulting lower bounds.

~~~sh
python3 -B pairs.py 2 85 50 42 14 48 3 5 10 3
python3 -B pairs.py 3 75 32 42 14 48 3 5 10 3
~~~

| Dimension | Event 0 | Event 1 | Event 2 | Sum in layer units |
|---|---:|---:|---:|---:|
| 2 | 0.00058726827734242 | 0.00034278656336873 | 0.00015875603633887 | 0.00108881087705002 |
| 3 | 0.00034493553023155 | 0.00036744373983224 | 0.00012840213555014 | 0.00084078140561393 |

The absolute gains after multiplication by $m_d$ exceed $0.00027220271926250$ in the plane and $0.00023287975074904$ in space. They may be used alongside any valid lower bound on the same capped vertex prices of DUAL.md, provided the triple contribution uses only active triples with the two price tests stated above.

The following optional checks use NumPy and floating point. The first two recompute the lower sums by a separate vectorized implementation with an alternate two-ball area formula. The third enumerates all triples on 960 finite samples, checks the mutual-pair identification, verifies the active-triple price tests, and compares the deterministic bound to the optimum from a full subset dynamic program. These diagnostics are separate from the directed inequalities.

~~~sh
python3 -B check_pairs.py 2 85 50 42 14 48 3 5 10 3
python3 -B check_pairs.py 3 75 32 42 14 48 3 5 10 3
python3 -B check_pair_prices.py
~~~
