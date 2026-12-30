# An explicit positive gain from outside partners

This estimates $\lambda(z'-z)$ directly. We never subtract a lower bound from another lower bound to infer a gain. Prices and the limiting argument are in DUAL.md.

## Geometry of a triple

Use the unique ordering $x,y,z$ with $|xy|=\rho s<|xz|=s<|yz|$. In this section scale lengths by $s$ and write $K$ for the filled triangle in these units. Insert the nearest outsider $p$ to $K$ at distance $t$, retaining only $1<t<16$. Conditional on the triangle the closest point of the outside process is unique almost surely. All retained triples are single-linkage triples. The nearest distances are $\rho,\rho,1$ and the three vertex prices, in units of $s$, are $\rho/2,\rho/2,Y$ with
$$1/2\le Y\le P(\rho)=\min(c,(1+a-a\rho)/2).$$

We bound the largest old cost at a vertex, $Y+z_T/s$. Define
$$
Z(j)=\max\{P,(1-c)j,((1-a)j+a)/2\},\qquad
X(j)=P+\max\{(1-c)j-\rho/2,(1-a)(j-\rho)/2\}.
$$
If $p$ is within $j$ of $z$, the old cost is at most $Z(j)$ by testing that edge in $\Phi$. If it is within $j$ of $x$ or $y$, it is at most $X(j)$, since $j>1$. These bounds remain valid for zero old charge.

Partition $\rho,t$ into rectangles $(r,R]\times(l,T]$. Evaluate $P,X,Z$ at the lower ratio $r$, which increases the bounds. All rows of the following table use the projection of $p$ onto $K$. Write $v$ for the unit ball volume. Densities are relative to $dvt^{d-1}\,dt$. Let $e(t)=1/(2\pi t)$ in the plane and $1/(4t)$ in space, and $\eta$ be $1/2-R/6$ rounded down to the length mesh.

| Portion used | Relative weight | Upper bound $B$ for the old cost |
|---|---:|---|
| A portion of the vertex fan at $z$ | $\eta$ | $Z(T)$ |
| Remaining vertex fans | $1-\eta$ | $\min\{Z(T+1+R),X(T)\}$ |
| First half unit on each long edge from $z$ | $e(t)$ | $Z(\sqrt{T^2+1/4})$ |
| Next half unit on each long edge | $e(t)$ | $Z(\sqrt{T^2+1})$ |
| Edge $xy$ | $\rho e(t)$ | $X(\sqrt{T^2+R^2/4})$ |

To justify the weights, the vertex normal cones together cover all directions up to null sets. In space the in-plane azimuth is uniform. At $z$ the angle is at most $2\arcsin(\rho/2)\le\pi\rho/3$. Indeed for sides $1,L\ge1$ about that angle its cosine is $(1+L^2-\rho^2)/(2L)$, minimized for $L\ge1$ at $L=1$. The last inequality uses convexity of arcsine on $[0,1/2]$. Thus the fraction of vertex directions at $z$ is at least $\eta$. Split off exactly this much. Any residual part there can use the second bound because the first is at most the second, explicitly checked after rounding. For the other vertices use the diameter bound $1+R$. This split takes place before any averaging or numerical approximation.

Per unit length along an edge the projections have density one in the plane and $\pi t$ in space, by the outward half-cylinder. Pythagoras gives the listed distances. The long edges both have length at least one. Unused edge length and the face in space are discarded. The edge weights in the code are evaluated at $l$ together with the factor $l^{d-1}$, since $t^{d-1}e(t)$ is nondecreasing. All retained measures can therefore be minorized independently of triangle orientation.

## An event sufficient for a price increase

All geometry still uses units $s$. Let $G$ be $l/2$ rounded down minus $B$ rounded up, and discard nonpositive gaps. For $1\le j\le M$ use
$$
g=B+\lceil jG/M\rceil_U,\qquad
L=\max(T,\lceil g/(1-c)\rceil_U),\qquad
k=\lfloor(l-g)/c\rfloor_U .
$$
Here $B$ is already rounded upward, and mesh rounding is to multiples of $1/U$ with $U=10^8$. Thus $g\le l/2$.

Let $\nu$ point from the projection to $p$, with unit length. Let $W$ be the outward open half-ball of radius $k$ at $p$ cut out by $(w-p)\cdot\nu>0$. Require one or more points of the residual Poisson process in $W$ and none in
$$F=\{q:\operatorname{dist}(q,K)\le L\}\setminus W.$$
The residual process excludes the three vertices and the inserted $p$.

The supporting plane at the projection shows every member of $W$ is farther than $t$ from $K$. Thus $p$ is indeed the unique closest outsider almost surely. Even if several points are available, we charge this configuration only once. The prices at $p$ and each such companion are at most $ck\le l-g$ because each has a neighbor at distance at most $k$. Every other outsider has distance $D$ to each triple vertex at least $L$, so $D-y_q/s\ge (1-c)D\ge g$ in normalized units. For $p$ and all companions the same inequality follows from $D\ge l$. Also $D/2\ge g$ for every outsider. Therefore $z'_T/s\ge g-Y$ and $(z'_T-z_T)/s\ge g-B\ge jG/M$.

Events at different levels may overlap. If $m$ levels occur, the largest successful index is at least $m$. The lower bound $(G/M)\sum_j 1_{E_j}$ therefore holds pointwise. It does not require independence or disjointness of levels. The last event alone implies a strictly positive increment.

## Averaging the void volume

Write $w=vk^d/2$ and let $h$ denote the actual volume of $F$. For fixed placements the event probability is
$$e^{-hs^d}(1-e^{-w s^d}).$$
If the triangle has area $A$ and perimeter $P_K$, its tube of radius $L$ has volume $A+P_K L+\pi L^2$ in the plane. In space it has volume $2AL+\pi P_KL^2/2+4\pi L^3/3$, obtained by slicing parallel to the triangle. Subtract at least $(v/2)\min(k,L-T)^d$ from this volume because the indicated half-ball lies in both the tube and $W$.

For the angle $\theta$ between $y-x$ and $z-x$, the allowed directions satisfy $\cos\theta<\rho/2$. Relative to half the directions the angular mass is $1+2\arcsin(\rho/2)/\pi$ in the plane and $1+\rho/2$ in space. Lower bounds used are $f(r)=1+(r+r^3/24)/\pi$ and $1+r/2$, respectively. Under the uniform law on the allowed directions, $\mathbb E\cos\theta$ is at least $-2/\pi$ or $-1/2$ by including the opposite hemisphere and adding directions with positive cosine. Hence $A\le R/2$ and, by concavity of the square root,
$$
\mathbb E P_K\le 1+R+\sqrt{1+R^2+\kappa R},
\qquad \kappa=4/\pi\ \text{or}\ 1 .
$$
Using these estimates in the tube formula and subtracting the guaranteed overlap gives an **upper bound on the mean** $H\ge\mathbb E h$. The subtraction is valid for each orientation and each retained projection. The sector measures used above are uniform lower measures at fixed $\rho,t$. The same averaging therefore applies separately to each row. This avoids biasing the angle law toward longer edges or wider cones.

## Integration, probability and rounding

The two triangle directions supply the measures $dv$ and at least $dv f(r)/2$. The inserted outsider supplies $dv$ times the sector fraction. The radial factors are $s^{d-1}ds,\rho^{d-1}s^d d\rho,t^{d-1}s^d dt$. There is an extra $s$ for price. For $b=3+1/d$ the radial integral is
$$
\int_0^\infty s^{3d}e^{-h s^d}(1-e^{-w s^d})\,ds
=\frac{\Gamma(b)}{d}\{h^{-b}-(h+w)^{-b}\}.
$$
The difference is decreasing and convex in $h>0$ and increasing in $w$. Thus Jensen's inequality allows the use of $H$ and a lower bound on $w$. With $a_i$ the listed relative measure at $r,l$, the lower sum consists of
$$
\frac{d^2v^3\Gamma(b)}{2}(R-r)(T-l)(rl)^{d-1}f(r)\,a_i
\frac{G}{M}\sum_{j=1}^M\left[H_j^{-b}-(H_j+w_j)^{-b}\right].
$$
For the intensity of triples satisfying the last event remove $s$ from the integrand, put $b=3$, use $\Gamma(3)=2$ and use only level $M$ with weight one. Three times this intensity lower-bounds the probability that a typical Poisson point belongs to a triple with strict improvement. Each qualifying anchored triple sends one unit of count to each vertex, and disjointness makes an incoming count either zero or one. Equivalently, integrate the three possible translations to a tagged vertex in the insertion formula. This is a lower bound on a sufficient event, with no inference about the frequency of success in the numerical search.

The script `partners.py` uses $N=144$ subintervals for $\rho$ and for each of $[1,2],[2,4],[4,8],[8,16]$ in $t$, with scaled integer endpoints. It sets $M=32$. It bounds $\pi$ with alternating arctangent sums in Machin's identity. It checks $\Gamma(7/2)=15\sqrt\pi/8>3.3233$ and $\Gamma(10/3)=28\Gamma(1/3)/27>2.778$ using $\Gamma(1/3)=3\int_0^\infty e^{-x^3}dx$ and the odd Taylor polynomial through degree 39 in $x^3$ on $[0,2]$. Volumes and lengths use scale $U$. For the inverse powers use an integer floor root plus one in the denominator of the positive term, and the floor root in the subtracted term. Round the difference down at scale $10^{23}$ and replace negative lower bounds by zero. The output floors to 17 places.

| Dimension | Additional charge per point | Probability of participation |
|---|---:|---:|
| 2 | 0.00015095144376444 | 0.00082308670441600 |
| 3 | 0.00011212007360566 | 0.00210049202406237 |
