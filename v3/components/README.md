# Counting odd components after the triples

Match an even sample of $n$ independent uniform sites of a $d$-cube of volume $n$, with $d=2,3$. Use Euclidean lengths per site. The cap $c$ is $3/4$ in the plane and $33/50$ in space. All distances are distinct almost surely. The proof first gives a finite correction, then estimates its mean. The geometric idea goes back to [Kruskal's spanning tree algorithm](https://doi.org/10.1090/S0002-9939-1956-0078686-7) and the application of odd cuts to this problem by [Lluis Eriksson](https://airr.science/papers/ARR-2026-08X5PJ5GBK975RMD/versions/v1/).

## 1. A finite correction on the same components that count an MST

For a radius $t>0$ form the graph joining pairs at distance at most $2t$. If $N(t)$ counts its components, Kruskal gives the terminal MST length $2\int_0^\infty (N(t)-1)\,dt$ because precisely $N(t)-1$ selected edges are longer than $2t$. Neither a forest nor a perfect matching generally uses the same long edges. The useful transfer is the nesting of the components.

Write $h_i$ for site $i$'s nearest distance, $r_3(i)$ for its third nearest distance, and $D_{ij}$ for pair distances. Count a component $S$ at $t$ if it has odd size at least five and
$$
 c h_i\le t,\quad r_3(i)\le2t\quad(i\in S),\qquad
 D_{ij}-c h_j\ge t\quad(i\in S,\ j\notin S).                         \tag{1}
$$
Call the count $N_*(t)$. Every perfect matching must cross each such component. The proposed extra charge is
$$
 \int_0^\infty N_*(t)\,dt.                                             \tag{2}
$$

**Compatibility condition.** Suppose a previous estimate can be paid by two nonnegative endpoint payments on each used edge, summing to at most its length. A single-linkage triple here means a whole three-site component in the graph of all edges of length at most some $L_T>0$ depending on the triple. Outside a disjoint family of these triples each payment at $i$ is at most $c h_i$. On exiting a triple $T$, any payment above $c h_i$ must be at most $D_{ij}/2$ and at most $r_3(z)/2$ for some $z\in T$. Payments on edges inside a triple can be arbitrary subject to the original budget.

The condition suffices to add (2). For an edge $ij$ in the matching fix its previous payments $p_i,p_j$. Every counted component containing $i$ and excluding $j$ contains any old triple touching $i$. Indeed graph components at ordered thresholds are nested or disjoint, and the counted one is larger. Thus $p_i\le t$. At the other end $p_j\le\max(D_{ij}/2,c h_j)$. By (1) the radii charging the $i$ end are all contained in
$$
 [p_i,\min(D_{ij}/2,D_{ij}-p_j)].
$$
Only one component can charge this end at a given radius. The opposite endpoint uses the reflected interval inside $[D_{ij}/2,D_{ij}-p_j]$, with empty intervals ignored. These two lengths together cost at most $D_{ij}-p_i-p_j$. This pays every crossing of every counted component, even two disjoint components joined to each other or a long chain of nested ones. Integration counts each component only once in (2). No factor $1/2$ is needed in front.

**The inherited payments.** In [the planar guard](../GUARD.md) and [the compensated spatial rule](../../v2/source/STRIP.md), a dropped triple is already paid by the capped vertex prices. A retained triple has pair $x,y$ of length $r$, third point $z$ with middle side $L$, and $Z$ the nearest distance from $z$ to a site outside the triple. Its adjusted third price $Y$ satisfies $Y\ge r/2$. For triple credit $s$, the exit demands at $x,y$ are bounded by $r/2+s$, while that at $z$ is at most $Y+s\le Z/2$. The guard gives the other bound $D_{ij}/2$ on the exit demands. As at most two of the three closest neighbours of $z$ can be inside the triple, $Z\le r_3(z)$. This verifies the condition. For [the spatial calculation](../triple/SPACE.md), [the asymmetric exit test](../../v2/source/LONG_EDGE.md) only decreases the first demand. When paying a set of certified layers, take the supremum of their demands or a limit at their supremal layer. Its value covers the measure of the layers. No interval property is required. Internal slack stays with the original triple. In particular (2) also applies without any triple calculation to capped edge-feasible prices alone.

## 2. A closed-form positive term in every dimension

Take an even $k\ge4$. At a tagged point let $r$ be the distance to the $k$-th neighbour and $R$ that to the next. The $k+1$ inner sites satisfy (1) for
$$
 r\le t\le (1-c)(R-r).
$$
They lie in the ball of radius $r$ about a site and have diameter at most $2r$. Every exit has length at least $R-r$, and $h_j\le D_{ij}$ at its opposite endpoint. Since $c\ge1/2$, the inner sites form a whole component up to null endpoint issues. There are at most $k+1$ choices of tag. For $1/2\le c<1$, the resulting gain per site is at least
$$
 \frac{\Gamma(k+1/d)}{\kappa_d^{1/d}\Gamma(k)}
 \frac{1-c}{dk(k+1)}
 \left(1+\frac{1}{1-c}\right)^{-dk}.                                     \tag{3}
$$
Indeed $\lambda=\kappa_dr^d$ has density $\lambda^{k-1}e^{-\lambda}/\Gamma(k)$ in the unit-rate Poisson limit. At $t=ur$ the conditional annulus void probability is $\exp(-\lambda[(1+u/(1-c))^d-1])$. Integrate first in $\lambda$ with the factor $r$ from $dt$, then over $u\ge1$. Formula (3) is a simple alternative to the next calculation. For example $k=4,d=2,c=3/4$ gives exactly $0.0000000175$. It is included in neither the input nor the extra sum as a second gain.

## 3. Better accounting for a tagged component

Still use the $k$-th neighbour to set $r$ and work in units of $r$. The inner configuration $S$ comprises the origin, $k-1$ independent uniform points of the unit ball, and one independent uniform point on its sphere. This follows by conditioning on the ordered radii, with the angular variables unchanged. The exterior is an independent Poisson process of intensity $\lambda$ in units where the unit ball has volume one.

For $a\le u=t/r\le b$ with $c\le a<b$, the star at the origin ensures connectivity and $c h_i\le t$. Require every noncentral point to have at least two other noncentral points within $2a$. Call this inner event $G$. Then $r_3(i)\le2t$ throughout $S$. Use the following functions of $z\in[0,1]$ for $L\ge1$.
* $p(z,L)$ is the chance a uniform ball point is farther than $L$ from a fixed point at radius $z$.
* $q(z,L)$ is the corresponding sphere probability.

Both increase weakly with $z$. For the sphere and each concentric subsphere of radius $s\le1$, the cosine cutoff $(z^2+s^2-L^2)/(2zs)$ is nondecreasing. To compute them, use zero for $L\ge1+z$. Otherwise put $A=(1+z^2-L^2)/(2z)$ and $B=(L^2+z^2-1)/(2Lz)$. Write $C_d(x)$ for a sphere cap fraction above height $x$ and $H_d(x)$ for a ball cap fraction. Then
$$
 q=C_d(-A),\quad p=1-H_d(A)-L^dH_d(B),
$$
$$
 C_2(x)=\arccos x/\pi,\quad H_2(x)=C_2(x)-x\sqrt{1-x^2}/\pi,
 \qquad C_3(x)=(1-x)/2,\quad H_3(x)=(2+x)(1-x)^2/4.
$$
The ball formula splits the lens along its common chord or circle.

For $L=2a$ write $p=p(z,L),q=q(z,L)$, $p_*=p(1,L)$. A union bound over failing points gives a lower bound $g$ on $\Pr(G)$ by truncating the following expression below at zero,
$$
 1-p_*^{k-2}(k-1-(k-2)p_*)
 -(k-1)\int_0^1[p^{k-2}+(k-2)(1-p)q p^{k-3}]\,d(z^d).                 \tag{4}
$$
The two terms count at most one close point among $k-1$ ball points or among $k-2$ ball points and one sphere point. Both are increasing events in the far indicators. Skip cells with $g=0$.

At absolute radius $t$ let $m$ count sites of $S$ whose maximum distance to all others is at most $t/c$. Each tag giving a score is one of them. Such a tag has $S$ as its $k+1$ nearest sites including itself because the exterior is beyond $2t$. Divide by $m$ prior to summing over the tags. For the upper estimate on $m$ replace $u$ by $b$ and set $L=b/c$. Using $p,q,p_*$ now at this width, the conditional mean of $m$ given $G$ is at most
$$
 M=\min\left(k+1,1+\frac{(1-p_*)^{k-1}+
 (k-1)\int_0^1(1-q)(1-p)^{k-2}\,d(z^d)}{g}\right).                  \tag{5}
$$
The numerator inside the fraction is the unconditional expected number of alternative tags at the enlarged width. This adjustment matters for a compact cluster with several eligible centres.

## 4. Exterior sites and the test for an affordable neighbour

Let $U(x)$ be the normalized volume of the union of balls of radius $x$ centred on $S$. For an exterior site $y$ put $x=\operatorname{dist}(y,S)$ in the current units. Keep the union at $2b$ empty of all further sites. For $2b<x<b/(1-c)$ require an exterior neighbour of $y$ within $K=(x-b)/c$. Beyond that range $h_y\le x$ already suffices. Together these requirements imply (1) through the whole cell.

The ordered Poisson argument of [Gast v2, TRIANGLE, equation (1)](../../v2/source/TRIANGLE.md) applies because $K$ increases in $x$. To see this, expose thin layers from greatest $x$ to least. Adding a single new point requires a companion in the already exposed region. Requiring prior success only outside its companion ball is weaker than prior success. Conditioning off that ball, adding points in it only helps the weakened event. Its intersection with occupation of the ball therefore has probability at least its unconditional probability times the unconditional occupancy probability. With the new point inserted all points in the companion ball have a valid witness since their allowed radii are at least $K$. Sum the zero and one point probabilities for each layer, multiply, and refine. Volumes of thin layers tend uniformly to zero by continuity of the finite union volume, the error from replacing their upper edge by $x$ is bounded by the layer volume, and the sum of squared volumes tends to zero. The initial ball is already accounted for in the density of $\lambda$.

With $W(x)$ any lower bound for the normalized volume in $B(y,K)$ lying beyond the union at $x$, the success probability including the factor $e^{-\lambda}$ of that density is at least
$$
 \exp\left(-\lambda U(2b)-\lambda\int_{2b}^{b/(1-c)}e^{-\lambda W(x)}\,dU(x)\right).     \tag{6}
$$

All directions from $y$ towards $S$ lie in a cone of half-angle at most $\arcsin(1/x)$ about the direction to the origin, because $|y|\ge x$ and $S$ lies in the unit ball. At radius $v\le K\le x$ about $y$, any covering ball of radius $x$ requires cosine at least $v/(2x)$ with its centre direction. The blocked region is therefore contained in a cap of angular radius at most $\pi/2-\arcsin(v/(2x))+\arcsin(1/x)$. Integrate the remaining fraction in $d(v^d)$ to obtain
$$
 W_2=K^2\left(\frac12-\frac{\arcsin(1/x)}\pi+\frac{K}{3\pi x}\right),\quad
 W_3=K^3\left(\frac12-\frac1{2x}+\frac{3K\sqrt{1-1/x^2}}{16x}\right).
$$
The first uses $\arcsin z\ge z$. The second uses $\sqrt{1-z^2}\le1$ in the negative term of the cosine difference. Both bounds increase with $x$.

## 5. Integrating the union of balls

For an independent uniform axis let $H$ be the maximum projection of the sites of $S$, including zero. The radial extent of the union along this axis is at most $x+H$. Thus $\mathbb E[U(x)\mid G]\le B(x)$ where $B$ is a polynomial upper estimate for $\mathbb E[(x+H)^d\mid G]$. For $0\le h<1$ its conditional tail is at most
$$
 T(h)=\min\{1,k C_d(h),[1-(1-C_d(h))(1-H_d(h))^{k-1}]/g\}.
$$
The middle expression holds for every shape by averaging directions. The last uses independence **before** conditioning on $G$. In particular the unconditioned support can be zero with probability $2^{-k}$. Use $\int_0^1 T(h)\,d(h^j)$ to bound moment $j=1,\ldots,d$ in the binomial expansion.

Let $\beta=k+1/d$. Average (6) divided by $m$ over the inner configuration conditional on $G$ and over $\lambda$ with density proportional to $\lambda^{\beta-1}e^{-h\lambda}$, at any fixed trial rate $h>0$. Jensen's inequality for the exponential, with $\mathbb E\log m\le\log M$, gives the following lower sum for the shell $[a,b]$,
$$
 (b-a)\frac{\Gamma(\beta)}{\kappa_d^{1/d}\Gamma(k)}
 \frac{g}{M}\,h^{-\beta}\exp\{\beta(1-F/h)\},                         \tag{7}
$$
$$
 F=B(2b)+\int_{2b}^{b/(1-c)}\left(\frac h{h+W(x)}\right)^{\beta+1}\,dB(x).
$$
Indeed $\mathbb E\lambda=\beta/h$ and weighting by $\lambda$ raises the gamma shape by one. The replacement of the conditional mean union by its upper bound is justified by integration by parts. With decreasing weight $f$ between zero and one, the coefficients of the first and last union volumes are $1-f(2b)$ and $f(b/(1-c))$ and the remaining measure is $-df$. All are nonnegative. No independence of the tag count and the union shape has been assumed.

Truncate $r$ first at a fixed constant. Every retained requirement examines a bounded region, all tag contributions are bounded, and the fraction of sample points near the boundary vanishes. The binomial process around an interior tag converges in total variation on that bounded window to an independent unit-rate Poisson process, by the count limit and the identical conditional positions. Remove the truncation by monotone convergence. The old estimates can use their own truncations. This justifies adding the nonnegative per-site gains.

## 6. Numerical record

[certify.py](certify.py) uses 152-bit Arb arithmetic with $k=4,6,8$, $a=c,c+1/200,\ldots,3-1/200$, $b=a+1/200$. Use 64 equal steps in $z$ for (4) and (5), right endpoints for failures and left endpoints for extra roots. Use 80 equal steps with left endpoints in the tail integrals, and 48 steps with left endpoints for the decreasing sweep weight in $F$. The trial rates are $B(2b)$ times $0.6,0.8,\ldots,1.8$. Take the best individual lower bound, then floor the cell at denominator $10^{23}$. Every term concerns a disjoint radius interval at each tag and component size.

| Number of sites | Plane numerator | Space numerator |
|---|---:|---:|
| 5 | 978653015066941564 | 22951314177522380 |
| 7 | 43425942120387324 | 399362567895721 |
| 9 | 1400743003488631 | 4402911657165 |
| Total | 1023479700190817519 | 23355079657075266 |

[audit.py](audit.py) uses 220-bit Arb, an intersection polynomial in space, a two-circle calculation in the plane, the discrete distribution of the rounded projection maximum, and differences of sweep weights instead of volume differences. Both implementations use the same arithmetic library and reproduce all 2,754 cell floors in [the saved ledger](certificate.json). The second implementation also checks that a change to two adjacent cells is detected when their sum stays fixed.
