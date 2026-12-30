# More price from planar pairs

This calculation **replaces all three 2D terms in PAIRS.md**. It uses $a=17/20$, $c=3/4$, $B=2c-1=1/2$. Interpret this note together with SPATIAL.md. It uses the same three disjoint events with the dimension and the modifications below. No old pair term is added again. Keep the vertex and triple terms at the same parameters.

| Event | Old 2D layer floor | New 2D layer floor |
|---|---:|---:|
| 0 | 0.00058726827734242 | 0.00112183028546571 |
| 1 | 0.00034278656336873 | 0.00058814508793578 |
| 2 | 0.00015875603633887 | 0.00021888396173675 |
| Sum | 0.00108881087705002 | 0.00192885933513824 |

At $m_2=1/4$ this gives 0.00048221483378456 in absolute units, a **net increase of 0.000210012114522055** over the original pair floor, before the separate correction in STRIP.md.

## Finite feasibility, counting and locality

Use the finite $T,F,P$ tests in SPATIAL.md at the planar parameters. The argument there only uses $0<a<1$, $1/2<c<1$ and $0<B<a$ in this application. In particular retain the ordinary test from an active third point to its nearer mutual endpoint. This keeps its price at most $Y$, as required by TRIANGLE.md. A first-step increase toward an active mutual endpoint is only allowed for a non-third outsider if $Z<2L-r$, which bounds every counted triple layer by $\sigma$ and leaves the required endpoint price exactly $r/2$. A second-step increase alone never exceeds the half-edge cap. These facts preserve all the old sufficient triple layers. The bounded searches and Palm transfer in SPATIAL.md apply with $d=2$. In particular the tester bounds the first outsider distance on every first-step edge being considered.

For the far part of event 0, the nearest point to $v$ is $w$, although the reverse need not hold. The marked tests imply $F_v\le r-r_w/2$ and $F_w\le r/2$. The latter uses the test toward $v$ itself. Both tag edges are unmarked and have length at least $1+x$. The reduced void radius $j=2r-2s+1+x$ at $w$ therefore suffices as in SPATIAL.md. The near part retains the additional shell obligations. In particular the shell still has to be tested even at radii past $m$.

In events 1 and 2, replace the radial condition for $w$ by simply $|w|\ge1$. Both tests from the tag toward the mutual pair $v=e,w$ permit at least $(1+x)/2$. Indeed event 1 supplies $Z<2L-r$ with the tag distinct from the third point, and event 2 supplies $Z<J(1,r)$ with the tag as the third point. In either case the replacement applies toward **both** endpoints, so the test toward $w$ permits at least $|w|-r/2\ge1-r/2\ge(1+x)/2$. Point $w$ may fail the old test. The nearest point $e$ still fails it and uniquely determines $w$ in both events. A separate active-third strip at $J(1,r)\le U<1+x$ is outside event 2 and is not included here.

In event 0, $e$ passes the ordinary test and the closest ordinary failure determines $v$, then $w$. Only the designated pair can fail an ordinary test in each event. This proves uniqueness of the ordered insertions and disjointness from the ordinary survival event and from one another. The event-1 witness and the event-2 witness requirements remain as in SPATIAL.md. All equalities among independent radii defining boundaries are null.

## Probability and radial cells

Use normalized areas $dp/\pi$. The weighted intensity has gamma shape $3/2$. The same two extra insertions give shape $p=7/2$ and multiplier $2^2(3/2)(5/2)=15$. The sweep over the remaining obligations, witness occupation by conditional monotonicity, cumulative shell volumes, Jensen at $H=(3H_0+H_{\rm last})/4$ and concave witness interpolation in SPATIAL.md hold with these parameters. In particular the exponent uses $-p R_*/f_p(H,W)$, and each summand in $R_*$ uses $f_{9/2}$. The sweep uses thresholds fixed by the inserted points and the location of each candidate. Ties in a bounded level set have zero area, by the circle descriptions. Only witness sites with no remaining candidate obligation are used.

Retain the $x,z,\eta$ cells and Jacobians of SPATIAL.md. The radial factors are now $sr$, $Lr$, $Ur$ in events 0, 1, 2. Integrate the lower affine interpolation in $\eta$ by averaging its two endpoints. The retained direction at $w$ has $D=1$ in both events 1 and 2. All unit probabilities for angles are circular.

## Changes to the geometric bounds

Use $A,G$ for the clamped cosine-rule width and maximal angular width in SPATIAL.md. For radius $\alpha$ the circular fraction is $f(\alpha)=\alpha/\pi$. For two arcs with half-widths $\alpha,\beta\in[0,\pi]$ and separation $\theta\in[0,\pi]$, the exact fraction outside both is
$$
E=\left[1-\frac{\alpha+\beta+\min(\alpha+\beta,\max(\theta,|\alpha-\beta|))}{2\pi}\right]_+ .
$$
For nested arcs the union has length twice the greater half-width, for disjoint arcs twice their sum, and in the remaining case $\alpha+\beta+\theta$ capped at $2\pi$. This proves the expression and monotonicity. A retained fraction $F$ of polar angles adjoining $\pi$ has equal-mass cutpoints $\pi(1-F(n-j)/n)$ for $0\le j\le n$. Both orientations have the same probabilities by reflection. For disk intersections use the same sum of two cut terms with **squared** radii and normalized circular segment
$$
C(t)=\big(\arccos t-t\sqrt{1-t^2}\big)/\pi
$$
at each clamped cosine $t$.

All normalized ball volumes are replaced by disk areas. In particular integrate $2\rho\,d\rho$ over a search disk. The common cap with cosine $\rho/(2M)$ leaves at least $1/2+\rho/(2\pi M)$ by $\arcsin t\ge t$. Thus $V_0(k,M)=k^2(1/2+\kappa k/M)$ with $\kappa=1/(3\pi)$. The code calls this coefficient `c` in geometry2.hpp, separate from the price cap. A rotating circular arc adds at most the rotation divided by $2\pi$. There is **no** sine improvement in dimension two. In the rotation estimate $V_2$ for outside candidates this removes the factor $Q/D$ in the cost. The angular saving $e_*$ still follows from the same cosine comparison. Across all integrated formulas for the search volume, replace cubed radii by squares and the curvature terms' fourth powers by cubes. For the available area $V_2$ this gives
$$
V_2=V_0(h,T)-(h^2-g^2)[\alpha+\delta-e_*]_+/(2\pi)-\kappa(h^3-g^3)(1/T-1/M).
$$
The second search in event 1 imposes the same radius-dependent condition on the companion and uses the same five shells. Its occupied area lower bound subtracts disk intersections. The two-dimensional version of the condition $\rho\le 7l/5<\sqrt2\,l$ uses exactly the same cosine derivative.

**Near shell.** At knot $k$ use $P=\max(R,k)$ and $T=1+a(k-b)$ in the notation of SPATIAL.md. An upper cumulative area is
$$
1+2P^2-I(1,P,S)-I(P,P,R)
 +\min\{T^2-1,2(S^2-P^2)f(G(s,P,T))\}.
$$
The first three disk terms cover both the core and all candidates with $\mu\le P$. Any remaining candidate of threshold at most $k$ lies in the tag annulus $1<|p|\le T$ and in one of two annuli with $P<\mu\le S$. Seen from either pair member, the latter annulus at radius $\rho\ge P$ meets the radius-$T$ tag disk in fraction at most $f(G(s,P,T))$, because the pair centers are at distances at least $s$ from the tag. Taking the smaller upper bound proves the displayed formula. At knot zero it covers the prescribed void. The suffix minima and running lower bounds on available areas are justified by nesting.

**Distance ordering for outside candidates.** Use the same lower distance $d_0=\max(h,q)$, exclusion half-width $\psi_0=\min_{p=s,S;w=t,T} A(p,w,d_0)$ and whole-circle candidate quantile $z$. If a candidate with that quantile has nearer pair distance $d$, all earlier directions occur in the union of two arcs of half-width at most $G(s,t,d)$. Their axes are separated by at most $A(s,s,R)$. This union also contains the forbidden arc of half-width $\psi_0$ about $v$. The excluded arc has no candidate among the ordered locations and is charged only once. Double counting the two arcs or rotating one onto the other gives
$$
f(G(s,t,d))\ge F=\max\left(\frac{z+f(\psi_0)}2,\ z+f(\psi_0)-\frac{A(s,s,R)}{2\pi}\right).
$$
Set $p'=\max(s,t)$, $q'=\max(\min(s,t),p'\cos(\pi F))$. Minimizing the opposite side by the cosine rule gives
$$
d^2\ge \max\{d_0^2,(p'-q')^2+2p'q'(1-\cos(\pi F))\}.
$$
Indeed, the longer adjacent side must be at least $p'$, and at fixed longer side $p''$ the shorter minimizing side is $\max(\min(s,t),p''\cos(\pi F))$. The minimized squared distance is nondecreasing in $p''$ on both branches. A quantile with $F>1$ has no actual candidate. The code only needs valid bounds where candidates exist. The remaining arguments for filling earliest bins first and for nesting the direction tests are as in SPATIAL.md. Radial candidate area is $[T^2-\max(t,u)^2]_+$.

## Directed replay

Run in this directory with a C++20 compiler supporting signed 128-bit integers. Keep assertions enabled.

~~~sh
g++ -O3 -std=c++20 planar.cpp -o planar
./planar 48 14 48 8 8 16 5 3 12
~~~

The three integers after “lower” are floors at scale $10^{17}$. For a smaller diagnostic use `./planar 9 3 12 4 5 8 3 2 6`. The argument order is identical to SPATIAL.md. The second grid is too coarse to beat the previous sum and must not be used in place of the first.

The dyadic scale, trigonometric table, signed-product rounding and final long division follow SPATIAL.md. For the power table at knots $u=i/4096$, bracket $u^{-1/2}$ by testing $u v^2$ outward against one. Divide twice by $u^2$ to enclose $u^{-9/2}$. Convex chords bound the function above and the adjacent chords extended into the cell bound it below. Multiplication by $u$ gives $u^{-7/2}$. The integral lower sum uses a lower endpoint of the negative exponent and repeated squaring of $[1+z/2^{18}]_+$ exactly as before. The C++ replay is the directed calculation. Floating diagnostics do not certify outward rounding.

### Small-grid cross-check

Run `python3 -B planar_float.py`. The separate floating implementation uses translated intervals for arc intersections and the triangle area formula for disk intersections. At the smaller grid it exceeds the three directed floors by 0.08666%, 0.03923% and 0.04695% respectively. The diagnostic compares at 0.4% relative tolerance and fails if the directed floor exceeds the floating result. It checks the transcription on a smaller grid and does not establish a second directed enclosure. During development the diagnostic initially used the wrong extremum for the first orientation and the smaller pair exclusion as the common radius in the outside-candidate calculation. The C++ used the conservative extremum and radius throughout. Fixing those two errors in the diagnostic resolved a 6.7% discrepancy in event 0.
