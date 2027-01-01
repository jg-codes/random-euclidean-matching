# A sweep bound for the full contribution from odd triples

This is the baseline triple calculation. For the final bound replace its numerical result by the estimate in [COVER.md](cover/COVER.md) plus the increment in [LONG_EDGE.md](LONG_EDGE.md). It includes the empty-union event. The proof uses the vertex prices, single-linkage triple selection and local limit of DUAL.md. Throughout $0<a<1$, $1/2<c<1$, and $d=2$ or $3$. The prices, using nearest distances $r_u$, are
$$
y_u=\min\left(c r_u,\ \tfrac12\left(a r_u+\min_{v\ne u}(|u-v|-a r_v)\right)\right).
$$
They satisfy $r_u/2\le y_u\le c r_u$ and $y_u+y_v\le |u-v|$ by testing each minimum against the other point. Retain all triples whose middle internal length is strictly smaller than every distance to an outside point.

## Paying for an odd triple

Label each triple $T=\{x,y,z\}$ uniquely so that $|xy|=\rho R<|xz|=R<|yz|$. We work in units of the **middle** length $R$ throughout. The nearest distances are $h_x=h_y=\rho$ and $h_z=1$. The prices satisfy $y_x=y_y=\rho/2$ and
$$
y_z\le Y=\min((1+a-a\rho)/2,c).
$$
For an outgoing edge from a triple vertex $i$ to an outsider $p$ of length $D$ write
$$
g_{ip}=[\min(D/2,D-y_p)-y_i]_+,\qquad
G_i=\min_{p\notin T}g_{ip}.
$$
As in DUAL.md, the vertex prices and the outgoing charges can be paid simultaneously on any matching edge. If both endpoints take a positive outgoing charge, each costs at most $D/2$ in total. When one endpoint takes a positive charge the $D-y_p$ restriction covers the other vertex price. With no positive charge the vertex inequality suffices.

The triples are disjoint by nesting of single-linkage components. Include the slack of each matched edge internal to $T$ in the budget of $T$ alone. If $z$ exits, this pays at least $G_z$, including when all three vertices exit. If $z$ stays inside, its matched edge pays at least $\sigma=1-\rho/2-Y\ge0$ above the vertex prices, and the remaining vertex exits. Every matching therefore pays the sum of vertex prices plus at least
$$
R\,\min\{G_z,\sigma+\min(G_x,G_y)\}
$$
per triple in physical units. The same bounded-local truncation and Palm limit of DUAL.md apply, since the nonnegative score is bounded by $R G_z$ and all $G_i$ use the same local tests.

## The sweep

At a fixed layer $t>0$ put
$$
m_x=m_y=\rho/2+[t-\sigma]_+,\qquad m_z=Y+t,\qquad b_i=2m_i-ah_i.
$$
It suffices for $\min(D/2,D-y_p)\ge m_i$ on every outgoing edge. The core and outer radii are
$$
C_i=\max(1,2m_i),\qquad B_i=\max\{C_i,\min(m_i/(1-c), b_i/(1-a))\}.
$$
Write $C,B$ for the corresponding unions of open balls. A void in $C$ ensures single-linkage isolation and all the half-distance tests. For an outsider $p$ write $r_p$ for its nearest distance. The two vertex price bounds
$$
y_p\le c r_p,\qquad y_p\le (a r_p+D-ah_i)/2
$$
imply the remaining guard at $i$ if
$$
r_p\le k_i(p)=\max\{(D-m_i)/c,\ (D-b_i)/a\}.
$$
When $D\ge B_i$ we have $k_i(p)\ge D\ge r_p$. For $p\in B\setminus C$ put
$$
k(p)=\min_{i:\,|i-p|<B_i} k_i(p).
$$
Any other outsider at distance at most $k(p)$ suffices. Inverting the two affine conditions, the union of the core and the locations swept before level $k$ equals, up to boundaries,
$$
A(k)=\bigcup_i B(i,A_i(k)),\qquad
A_i(k)=\min\{B_i,\max(C_i,\min(m_i+ck,b_i+ak))\}.
$$
Write $X(k)=A_x(k)=A_y(k)$ and $Z(k)=A_z(k)$. Then $1\le X\le Z$, since $m_x\le m_z$ and $b_x\le (1-a)\rho+2t\le b_z$.

At level $k=k(p)$, inversion gives $|p-i|\ge A_i(k)$ for every vertex $i$. At an active vertex $i$ attaining the minimum for $p$, $C_i\le D<B_i$, whence $k=k(p)\le D=A_i(k)\le Z(k)$ and $k\ge\max(h_i,1/(2c))$. All levels therefore lie between $\max(\rho,1/(2c))$ and $B_z$. There is no positive volume of ties, since the boundaries lie on spheres or equalities between affine functions of distances to distinct centers.

## Arbitrarily many outsiders

Normalize volumes by the unit ball volume $v$. Write $|\cdot|$ and $dp$ for this volume. The remaining Poisson process has intensity measure $\lambda=v R^d$ times normalized volume. For $p$ at level $k$ let
$$
W_p=B(p,k)\setminus A(k).
$$
A sufficient event is that $C$ is empty and every point $p$ in $B\setminus C$ has another point within $k(p)$. Its probability is bounded below by
$$
\exp\left(-\lambda |C|-\lambda\int_{B\setminus C}\exp(-\lambda |W_p|)\,dp\right). \tag{1}
$$

To prove this, partition the range of levels at knots $k_j$. For the process restricted to the complement of $A(k_j)$ let $P_j$ be the probability that every point of $B$ there has a neighbor within its own level in the restricted process. The terminal probability is one. Let $L=A(k_{j+1})\setminus A(k_j)$. If $L$ is empty, the restricted process succeeds with probability $P_{j+1}$. If it contains just one point $p$, write $W^+=B(p,k(p))\setminus A(k_{j+1})$. For the process on the complement of $A(k_{j+1})$ require success only for its points in $B\setminus W^+$. Call this weaker event $S^*$. Conditional on the configuration outside $W^+$, inserting points in $W^+$ can only preserve or create $S^*$ because the permitted neighbor distances at other locations are fixed. Hence
$$
\Pr(S^*,\,W^+\text{ occupied})\ge(1-e^{-\lambda|W^+|})\Pr(S^*)\ge(1-e^{-\lambda|W^+|})P_{j+1}.
$$
For the first inequality compare the probability of $S^*$ given zero points in $W^+$ to its unconditional probability. On the indicated event $p$ has a neighbor and every point in $W^+\cap B$ has $p$ as a neighbor within its own level, which is at least $k(p)$. All other tests still hold. Ignoring two or more points of $L$ gives
$$
P_j\ge P_{j+1}e^{-\lambda |L|}
 \left(1+\lambda\int_L(1-e^{-\lambda|W^+|})\,dp\right).
$$
The continuous clamped radii imply $\max |L|\to0$ as the mesh tends to zero. Since $0\le |W_p|-|W^+|\le |L|$, the accumulated approximation error is bounded by $\lambda^2\sum |L|^2$. The logarithm of each parenthesis differs from its linear term by at most $(\lambda |L|)^2/2$. Multiply over the partition and take the limit, including the independent core void, to prove (1).

## Companion volume from angular separations

For a point at level $k$, abbreviate $X=X(k),Z=Z(k)$. Consider a shell of radius $uk$ about $p$ for $0<u\le1$. A ball of radius $Q$ at distance $D\ge Q$ blocks a cap with cosine threshold
$$
((uk)^2+D^2-Q^2)/(2ukD).
$$
Minimizing over $D\ge Q$ gives $uk/(2Q)$ for $uk\le\sqrt2 Q$, and $\sqrt{1-(Q/(uk))^2}\ge1/\sqrt2$ otherwise. Enlarge the cap about the direction to $z$ to threshold $uk/(2Z)$. Enlarge the two others to the common threshold $u\min(\sqrt2,k/X)/2$, which is at least that of $z$.

Use angular separations in turns. The directions to $x,y$ differ by at most $c_1$ and to $x,z$ by at most $c_2$, where
$$
c_1=\arccos(1-\rho^2/(2X^2))/(2\pi),\quad
c_2=\arccos G(Z,X,1)/(2\pi),\quad
G(P,Q,L)=\min_{D\ge Q}\frac{P^2+D^2-L^2}{2PD}.
$$
The first bound follows from the cosine rule. For the second, minimize the cosine for a given distance $P\ge Z$ to $z$ and all distances $D\ge X$ to $x$. If $P^2>Q^2+L^2$, $G=\sqrt{P^2-L^2}/P$. Otherwise take $D=Q$. Both branches increase with $P$ when $P\ge Q$. Also $G$ increases with $Q$ by domain restriction.

Rotation of a cap of angular radius $\theta\le\pi/2$ through $\delta$ turns adds at most $\delta$ in area fraction in the plane and $\delta\sin\theta$ in space. In space project onto the plane of rotation. The azimuth is uniform conditional on the projected length, and the cap can meet only projections of length at least $\cos\theta$. These have probability $\sin\theta$, since the orthogonal coordinate is uniform on $[-1,1]$.

Let $\chi\le\min(\sqrt2,k/X)$ and $\zeta\ge k/Z$ be nonnegative bounds. The smaller cap can rotate from the direction of $z$ toward $x$ for at least $u[\chi-\zeta]_+/(4\pi)$ turns while remaining in the enlarged $z$ cap, by $\arcsin b-\arcsin a\ge b-a$ for $0\le a\le b\le1$. Set
$$
J=\min(c_2,[\chi-\zeta]_+/(4\pi)).
$$
The remaining rotation costs at most $c_2-uJ$ turns. Rotate the small cap again from $x$ to $y$ for a cost at most $c_1$. These bounds remain valid for any upper bounds on $c_1,c_2$ used throughout. In space the small cap sine is at most $\sqrt{1-u^2\chi^2/4}\le1-u^2\chi^2/8$. Thus the added fraction beyond the $z$ cap is at most
$$
L(u)=c_1+c_2-uJ-\mathbf1_{d=3}\frac{u^2\chi^2}{8}(c_1+c_2-J).
$$
The $z$ cap alone leaves at least $1/2+uk/(2\pi Z)$ in the plane and $1/2+uk/(4Z)$ in space. Integrating against the differential of $u^d$ gives
$$
|W_p|\ge k^d(\alpha+\ell),\qquad
\alpha=\frac12-c_1-c_2+\frac{dJ}{d+1}+
 \mathbf1_{d=3}\frac{3\chi^2}{40}(c_1+c_2-J),
\qquad
\ell=\begin{cases}k/(3\pi Z)&d=2,\\3k/(16Z)&d=3.\end{cases} \tag{2}
$$

## Gamma averaging at shape two

Set $\beta=2+1/d$. Average over the allowed orientation of $z$ relative to $y$, namely $\cos\angle yxz<\rho/2$. For the ordered triple integration insert $y$ at radius $\rho R$ and $z$ at radius $R$, with layer weight $R\,dt$. The two location differentials give radial factor $\rho^{d-1}R^{2d-1}\,d\rho\,dR$ and angular factors $(dv)^2$ times the admissible fraction $P_d(\rho)$ of orientations. Here $dv$ denotes $d$ times the unit ball volume. The label order is unique. Including the layer weight and changing variables to $\lambda=vR^d$ gives a lower bound for the full contribution equal to the integral in $d\rho\,dt$ of
$$
\frac{d}{v^{1/d}}\rho^{d-1}P_d(\rho)\,
\mathbb E_{\rm angle}\int_0^\infty \lambda^{\beta-1}\Pr(\text{success at }\lambda)\,d\lambda,
\qquad
P_d(\rho)=\begin{cases}
1-\arccos(\rho/2)/\pi&d=2,\\
(1+\rho/2)/2&d=3.
\end{cases}
$$

Choose a rate $h>0$ independently of the orientation. With $\lambda$ gamma of shape **two** and rate $h$, apply (1) and write the inner integral as an expectation with the extra factor $h^{-2}\lambda^{1/d}e^{h\lambda}$. Jensen's inequality for the exponential over both $\lambda$ and orientation gives
$$
\mathbb E_{\rm angle}\int_0^\infty \lambda^{\beta-1}\Pr(\text{success at }\lambda)\,d\lambda
\ \ge\ h^{-\beta}\exp\left(\frac{\psi}{d}+2(1-F/h)\right), \tag{3}
$$
where
$$
F=\mathbb E_{\rm angle}\left[|C|+\int_{B\setminus C} f(|W_p|)\,dp\right],\qquad
f(w)=\left(\frac h{h+w}\right)^3,\qquad
\psi=\int_0^\infty u e^{-u}\log u\,du.
$$
Indeed $\mathbb E\log\lambda=\psi-\log h$ and $\mathbb E[\lambda e^{-\lambda w}]=(2/h)f(w)$. The shape two choice makes the witness factors rational.

For a short certificate of $\psi>0.422784$, integration by parts gives $\psi=1+\int_0^\infty e^{-u}\log u\,du$. Write $H_N^*=\sum_{j=1}^N1/j$. Replacing $e^{-u}$ by $[1-u/N]_+^N$ in this last integral gives $N(\log N-H_{N+1}^*)/(N+1)$, by the substitution $u=Nt$ and integrating the series for $\log t$ in powers of $1-t$. Dominated convergence therefore gives $\psi=1-\lim(H_N^*-\log N)$. Moreover,
$$
\log(1+1/j)-1/(j+1)
=\int_j^{j+1}\frac{j+1-u}{u(j+1)}\,du
\ge \frac1{2(j+1)^2}.
$$
Summing from $N$ onward gives $\psi\ge1-H_N^*+\log N+1/(2(N+1))$. The code takes $N=2048$ and lower-bounds $\log 2$ by the first twelve terms of twice the inverse hyperbolic tangent series at $1/3$.

## Bounding the effective volume $F$

Work on a rectangle $[\rho_0,\rho_1]\times[t_0,t_1]$. Compute upper $x$ radii with $\rho_1,t_1$, upper $z$ radii with $\rho_0,t_1$, and reverse these choices for lower radii. Indeed $\sigma=\max(1-c-\rho/2,(1-a)(1-\rho)/2)$ decreases in $\rho$, so $m_x,b_x$ increase. Both $m_z,b_z$ decrease. All increase weakly with $t$. Write subscripts $-,+$ for the resulting bounds.

Choose knots $k_0,\dots,k_m$ from $\max(\rho_0,1/(2c))$ rounded down to $B_{z,+}$. Then $A(k_0)=C,A(k_m)=B$. For a slab $k_i\le k\le k_{i+1}$ use $X_-(k_i),Z_-(k_i),\rho_1$ for upper rotation costs $c_1,c_2$ in (2). Take
$$
\chi=\min(\sqrt2,k_i/X_+(k_i)),\qquad
\zeta=\min(1,k_{i+1}/Z_-(k_{i+1})).
$$
The ratios $k/X(k)$ and $k/Z(k)$ are nondecreasing. To see this divide the clamped affine functions by $k$, use nonnegativity of the intercepts and take reciprocals. The truncation at one uses $k\le Z(k)$ at every active location. Evaluate $\ell$ with $k_i/Z_+(k_i)$. Thus (2) with the lower $k_i^d$ multiplier gives a uniform lower volume $w_i=k_i^d(\alpha+\ell)$ on the slab. The expression for $\alpha$ increases with $\chi$ and decreases with $\zeta$. It is nonincreasing in each of $c_1,c_2$ including the dependence via $J$, as also follows from the cost of the rotations.

Let $F_i$ be upper bounds for $f(w_i)$, capped at one and then replaced by suffix maxima to make them nonincreasing. The basic upper sum for $F$ is
$$
H_0+\sum_{i=0}^{m-1}F_i(H_{i+1}-H_i), \tag{4}
$$
where $H_i$ bounds $\mathbb E_{\rm angle}|A(k_i)|$ from above. Indeed collecting the terms for each volume gives coefficients $1-F_0$, $F_{i-1}-F_i$ and $F_{m-1}$, all nonnegative. Replace the $H_i$ by suffix minima, valid by nesting.

### Exposed directions on a growing sphere

We subtract from (4) on two disjoint sets of locations, those with active vertex $z$ and those with active vertex $y$. We keep a subinterval $[l,u]\subset[k_i,k_{i+1}]$ where the relevant radius $P(k)$ grows at least at slope $\delta>0$. If $u\le l$ omit the term. The increment of $P^d$ is at least
$$
Q_i=(P_-(l)+\delta(u-l))^d-P_-(l)^d.
$$
More precisely, $d\cdot\delta(P_-(l)+\delta(k-l))^{d-1}\,dk$ is no larger than the radial differential of $P^d$ at almost every $k$, including intervals containing a change of affine branch.

On the sphere of radius $P(k)$ about the chosen vertex, take nested sets of exposed directions for $p$ indexed by $b$ increasing from zero to one. The sets will ensure that every point within $bk$ of $p$ outside this sphere avoids the other two balls of $A(k)$. In particular $p$ is outside those balls and has the chosen active vertex. The angular separation at the center between $p$ and any such potential companion is at most
$$
\phi_b=2\arcsin\left(\frac{bk}{2P(k)}\right)
\le \frac{\pi b k}{3P(k)}.
$$
This follows by the cosine rule, $k\le P(k)$, and convexity of arcsine. Thus it suffices to enlarge the angular exclusions on all spheres of radius at least $P(k)$ by $\phi_b$ and take directions outside them.

For shell fractions up to $b$ the only blocker is the active ball, of radius at most $Z(k)$. This leaves at least the single-ball fraction used in (2). The penalty $L$ can be removed for those shell fractions, saving at least $b^d$ of its full integral because $L$ is nonincreasing. The improved bound is therefore
$$
 |W_p|\ge k^d D_b,\qquad D_b=\alpha+\ell+(1/2-\alpha)b^d .
$$
Use the same conservative $\alpha,\ell$ as for $w_i$. Below we sometimes further increase $D_b$ in the plane.

Let $e_b$ lower-bound the fraction of directions in the chosen set, averaged over any specified orientation law. Starting from $F_i$, replace the current upper factor by the smaller of itself and an upper bound on $f(k_i^d D_b)$ at each successive positive $b$. Write $\Delta_b$ for the decrease and $S_i=\sum_b e_b\Delta_b$. Subtract at least $Q_i S_i$ from (4), multiplied by the probability of the orientation restriction if applicable. This follows by telescoping over the nested sets at each radius, then integrating. No independence of the angle and volume bounds is needed.

### Active vertex $z$

Here $P=Z$. Use
$$
 l=\max(k_i,1,m_{z,+}/c),\qquad u=\min(k_{i+1},B_{z,-}).
$$
Both affine functions have reached $C_z=2m_z$ by $l$ and the smaller reaches $B_z$ at $k=B_z$. Take $\delta=\min(a,c)$, improved to $a$ if $a\ge c$ and $(a-c)u\le a-m_{z,+}$, because the affine function with this slope stays below the other one.

Both other balls of $A(k)$ are covered in direction from $z$ by caps of angular radius $\gamma$. For a lower bound on $\cos\gamma$ put $P_0=Z_-(l)$, $X_1=X_+(u)$ and use
$$
 \max\left(0,\min_{1\le D\le1+\rho_1}
 \frac{P_0^2+D^2-X_1^2}{2P_0D}\right)
$$
clipped at one. This minimum uses $D=\sqrt{[P_0^2-X_1^2]_+}$ clamped to the indicated interval. It increases with $P_0\ge1$ on all three branches and decreases with $X_1$. Thus this works for all further spheres. The truncation at zero uses the actual $Z\ge X$.

Let $\omega$ be an upper bound in turns on the mean angle $xzy$. In space avoid the two caps enlarged by $\phi_b$. In the plane cover the original caps by one arc of length at most $2\gamma+\angle xzy$, then enlarge this arc by $\phi_b$ at both ends. Use $b=0,2/6,3/6,4/6,5/6,1$ and the averaged lower fractions
$$
e_b=\begin{cases}
[1-\omega-\gamma/\pi-b\kappa/3]_+&d=2,\\
[1-\omega-(1-\cos(\gamma+2\arcsin(b\kappa/2)))/2]_+&d=3,
\end{cases}
\qquad \kappa=\min(1,u/Z_-(u)).
$$
The rotation bound by the angle in turns remains valid also for a cap larger than a hemisphere by taking its complement. The positive part is permissible after averaging. If $P_0\ge X_1+1$ the $x$ ball cannot block any direction and we take $\omega=0$. If $P_0\ge X_1+1+\rho_1$ neither ball can block and we take every $e_b=1$.

The cosine rule gives $\angle xzy\le2\arcsin(\rho/2)\le\pi\rho/3$. A sharper mean bound uses $s=\cos\angle yxz$ and
$$
\cos\angle xzy=\frac{1-\rho s}{\sqrt{1+\rho^2-2\rho s}}.
$$
The angle increases in $\rho$ and in $s\le\rho/2$, by differentiation. The law of $s$ restricted to $[-1,\rho/2]$ also moves toward larger values as $\rho$ increases. Thus evaluate the mean at $\rho_1$ and split $[-1,\rho_1/2]$ into 96 equal intervals. Use each upper endpoint for the angle. In space the weights are $1/96$. In the plane they are the decreases in inverse cosine on the intervals divided by $\pi-\arccos(\rho_1/2)$. Take the smaller of the resulting upper bound in turns and $\rho_1/6$.

In the plane we also take the maximum of $D_b$ and
$$
 (1/2+\ell)(1+3b/\pi)/2.
$$
Indeed, the complement of the original covering arc has length at least $2\pi/3$. The direction of $p$ is at least $\phi_b$ from both ends of this complement. At each radius about $z$ at least $Z$, the part in $B(p,k)$ is an arc about the direction of $p$ of half-width $\eta\le\phi_1\le\pi/3$. At least $\min(2\eta,\eta+\phi_b)$ of this arc stays in the complement. This gives fraction at least $(1+\phi_b/\phi_1)/2\ge(1+3b/\pi)/2$ on every such circle. Integrate and use the single-ball estimate for $z$.

### A radial correction for $z$

At the left slab endpoint write $A=\alpha+\ell$, $K=k_{i+1}$. On an exposed set with coefficient $D\ge A$, for $k\in[l,u]$ we have
$$
\frac{f(k^d D)}{f(k_i^d D)}
=\left(1+\frac{D(k^d-k_i^d)}{h+k_i^d D}\right)^{-3}
\le1-\frac{3A(k^d-k_i^d)}{h+A(3K^d-2k_i^d)}.
$$
Use $D\ge A$ first, then $(1+x)^3\ge1+3x$ and $k\le K$. Thus every upper factor on the exposed sets, including the original $F_i$, can be multiplied by this same right side. Writing $R(k)$ for the fraction subtracted from one, the pointwise angular saving after averaging is at least
$$
S_i+(e_0 F_i-S_i)R(k).
$$
Indeed this is the sum of the initial saving $R(k)F_i$ on the $b=0$ set and the subsequent decreases multiplied by $1-R(k)$. Since $e_b\le e_0$, the displayed expression increases with $R(k)$. Replace the radial measure with the lower differential giving $Q_i$. Its density is nondecreasing on $[l,u]$, so the mean of the convex increasing $R(k)$ is at least $R((l+u)/2)$. For $z$ the subtraction from (4) becomes
$$
 Q_i\left[S_i+(e_0F_i-S_i)R((l+u)/2)\right].
$$

### Active vertex $y$

Here $P=X$, $\delta=\min(a,c)$, and we take
$$
l=\max\{k_i,(C_{x,+}-m_{x,-})/c,(C_{x,+}-b_{x,-})/a\},\qquad
u=\min(k_{i+1},B_{x,-}).
$$
These endpoints ensure the same affine growth as for $z$. Restrict to $\angle yxz\ge\pi/2$. Its conditional probability is at least $1/(2P_d(\rho_1))$. The distance $|yz|$ is then at least $\sqrt{1+\rho^2}$ and the angle $xyz$ is at most $\arccos(\rho_0/\sqrt{1+\rho_0^2})$ by the cosine rule. Call this last bound in turns $\omega_y$.

Use common angular radius $\gamma_y$ for the exclusions due to $x,z$. With $P_0=X_-(l)$, $Z_1=Z_+(u)$, $L=\sqrt{1+\rho_0^2}$, a lower cosine is
$$
 \min\left(\frac{\rho_0}{2X_+(u)},
 \frac{P_0^2+L^2-Z_1^2}{2P_0L}\right)
$$
clipped to $[-1,1]$. For $x$ this is the usual equal-ball threshold, which increases at larger radii. For $z$ minimize the cosine for a center distance of at least $L$. This minimum increases with sphere radius at all radii at least one, since $Z_1^2+1\ge L^2$. At $P_0\le Z_1$ the minimizing distance is $L$. The bound thus holds throughout.

Use $b=1/2,3/4,1$, $\kappa=\min(1,u/X_-(u))$, and
$$
 e_b=\begin{cases}
 [1-\omega_y-\gamma_y/\pi-b\kappa/3]_+&d=2,\\
 [1-\omega_y-(1-\cos\gamma_y)/2-\pi b\kappa/6]_+&d=3.
 \end{cases}
$$
In space the cap fraction increases by at most half the increase in angle since its derivative is at most $1/2$. Use the basic $D_b$ and subtract $Q_i S_i/(2P_d(\rho_1))$ from (4).

## Upper bounds for mean union volumes

For $H_i$ first enlarge the three radii to $X=X_+(k_i)$, $Z=Z_+(k_i)$, fixing the actual locations. With normalized two-ball overlap $I$, an upper bound is
$$
2X^d+Z^d-I(X,X,\rho_1)-I(X,Z,1)-\mathbb E_{\rm angle} M,
$$
where $M$ is the part of the $y,z$ overlap outside $x$. This uses the largest separation for the first overlap, since two-ball overlap decreases in center distance by slicing parallel to the line of centers.

Partition $0\le w\le1$ into $q$ intervals giving shells centered at $x$ with radii $P=X+\rho w$. These shells cover $M$, since the $y$ ball ends at radius $X+\rho$. At radius $P$ the $y,z$ cap thresholds are respectively
$$
\frac{P^2+\rho^2-X^2}{2P\rho}=w+\frac{(1-w^2)\rho}{2P},\qquad
\frac{P^2+1-Z^2}{2P}.
$$
Both increase with $w,\rho$ since $X\ge\rho$, $Z\ge1$. Clamp cosines to $[-1,1]$. In particular the $y$ cap has fraction at most $1/2$.

### The rearrangement step

Fix the two enlarged radii $X,Z$ above. In this section $v$ will denote a cap fraction. Let $p,v$ be the fractions occupied on a sphere about $x$ by the balls of $y,z$. With a fixed unit vector $e$ and independent uniform directions $Y,Z'$ define
$$
K_A(p,v)=\Pr\{Y\in C_p(e),\ Z'\in C_v(e),\ Y\cdot Z'\le A\},
$$
where $C_p(e)$ is the cap of fraction $p$ about $e$. Rotational invariance permits fixing the shell direction $e$ and randomizing both center directions before imposing the triangle condition. For the actual triangle this probability uses $A=\rho/2$ and is divided by $\Pr(Y\cdot Z'\le A)$, which is positive. We may decrease $A$ to $\rho_0/2$ in the numerator and increase it to $\rho_1/2$ in the denominator.

The function $K_A$ increases in each cap size. It also satisfies the following two properties.

1. Its increment from increasing one size is nondecreasing in the other size. The mixed rectangular difference is the probability of the two new annuli under the same angle condition.
2. It is convex in each size separately. For example, as $p$ grows, its marginal rate of increase is the fraction in $C_v(e)$ outside a cap with threshold $A$ around a direction on the current boundary of $C_p(e)$. The two axes separate as $p$ increases, so the intersection shrinks. For arcs this follows by translation, passing to complements if a cap exceeds a hemisphere. On the sphere it follows from the cap intersection derivative below. The same proof applies to $v$.

If both $p,v$ are nonincreasing functions of a common random radius, take two independent draws of that radius and swap the two $v$ values. Property 1 implies that the expected value of $K_A$ can only decrease. After the swap the arguments are independent, so two applications of Jensen by Property 2 give
$$
\mathbb E K_A(p,v)\ge K_A(\mathbb E p,\mathbb E v). \tag{5}
$$
This avoids a first-order loss from using only the worst cap sizes on a shell.

### The two means

The parameter of a shell is $w\in[w_0,w_1]$ as above. The two cap sizes at radius $X+\rho w$ decrease with $w$ and $\rho$ by the threshold formulas above. First reduce both sizes by using $\rho_1$ everywhere. In the probability law on this shell the density of $w$ is proportional to $(X+\rho w)^{d-1}$. Increasing $\rho$ to $\rho_1$ tilts this law towards larger $w$ because the density ratio is nondecreasing. Thus the mean of either decreasing size is bounded below using $\rho_1$ also in the radial law. Equivalently, apply the one-dimensional covariance inequality to the decreasing size and the increasing density ratio.

Put $L=X+\rho_1w_0$ and $R=X+\rho_1w_1$. The resulting means of the two cap sizes are exactly
$$
p=\frac{I(X,R,\rho_1)-I(X,L,\rho_1)}{R^d-L^d},\qquad
v=\frac{I(Z,R,1)-I(Z,L,1)}{R^d-L^d},
$$
where $I$ denotes normalized two-ball overlap. This follows by integrating the occupied fractions radially. Use (5) with these two means. Multiply the resulting angular bound by the smaller shell volume $(X+\rho_0w_1)^d-(X+\rho_0w_0)^d$. A zero lower volume needs no computation.

### Evaluating the angular probability

In the plane the directions of $Y,Z'$ relative to $e$ in half-turns must lie in the rectangle $[-p,p]\times[-v,v]$. Write $\theta=\arccos A$. Retain the two corners where the difference has absolute value at least $\theta/\pi$. Each corner is a right triangle of leg $[p+v-\theta/\pi]_+$ with a possible overhang of leg $[|p-v|-\theta/\pi]_+$ subtracted. This gives
$$
4K_A(p,v)=[p+v-\theta/\pi]_+^2-[|p-v|-\theta/\pi]_+^2.
$$
Here $p\le1/2$, $v\le1$ and $\theta\le\pi/2$, so the opposite angular cutoff does not remove any additional area.

For space put $C=1-2p$, $D=1-2v$, so $0\le C\le1$ and $-1\le D\le1$. For fixed $u=e\cdot Y$ consider the part of cap $D$ about $e$ outside cap $A$ about $Y$. Swapping the two caps changes the fraction by $(A-D)/2$, by subtraction of their areas. Thus sorting the two cosine thresholds as $a=\min(A,D), b=\max(A,D)$ leaves an additive contribution $[A-D]_+(1-C)$ to $4K_A$. This contribution alone is always valid, even if $D$ is negative. The remainder integrates the part of the smaller cap $b$ outside the larger $a$.

Set
$$
q=AD,\qquad r=\sqrt{(1-A^2)(1-D^2)},\qquad s=C-q.
$$
We use a positive correction only if $|s|<r$. In the partial overlap interval $q-r<u<q+r$, the normalized intersection $H(u)$ of the two caps has
$$
H'(u)=\frac{\sqrt{r^2-(u-q)^2}}{2\pi(1-u^2)}.
$$
Indeed, rotate one axis away from the other through a unit angle. The normal velocity of its cap boundary at azimuth $\psi$ measured toward the other axis is $-\cos\psi$. The moving boundary with threshold $a$ contributes only where $\sqrt{(1-a^2)(1-u^2)}\cos\psi>b-au$. Integrate the velocity over this arc with line element $\sqrt{1-a^2}\,d\psi$, divide by $4\pi$, then divide by $-\sqrt{1-u^2}$ to differentiate with respect to the cosine of the separation. Outside partial overlap the intersection is constant by containment, disjointness or coverage of the sphere. This also proves the monotonicity needed in (5).

For $|s|<r$ the smaller cap is inside the larger at $u=q+r$. Integrating by parts with $u$ uniform on $[-1,1]$ gives
$$
4K_A=[A-D]_+(1-C)+
\frac1\pi\int_C^{q+r}
\frac{(u-C)\sqrt{r^2-(u-q)^2}}{1-u^2}\,du.
$$
Use $u=q+r\cos t$ and split $2(u-C)/(1-u^2)=(1-C)/(1-u)-(1+C)/(1+u)$. The needed primitive follows by differentiation, for $k>|z|$,
$$
\int_0^T\frac{z^2\sin^2 t}{k-z\cos t}\,dt
=kT+z\sin T-\sqrt{k^2-z^2}\arccos\frac{k\cos T-z}{k-z\cos T}.
$$
Use $(k,z)=(1-q,r)$ and $(1+q,-r)$, with the continuous limit at equality. Write
$$
g=\sqrt{r^2-s^2},\qquad \Theta=\arccos(s/r),\qquad
\Phi=\arccos\frac{(1-q)s-r^2}{r(1-C)},\qquad
\Psi=\arccos\frac{(1+q)s+r^2}{r(1+C)}.
$$
The added term above is
$$
\frac{2g-2(C+q)\Theta-(1-C)|A-D|\Phi+(1+C)|A+D|\Psi}{2\pi}.
$$
The absolute values result from $\sqrt{(1\mp q)^2-r^2}=|A\mp D|$. This accounts for a cap $D$ larger than a hemisphere. When a coefficient vanishes take the continuous limit. The calculation uses no correction at unresolved endpoint cases.

## Directed arithmetic and checks

### Constants and overlaps

The script `triple.py` uses integer arithmetic and helpers from `best.py`. Lengths and fractions generally use scale $U=10^8$. Prices temporarily use $200U$. Inputs $a,c$ are integer percentages. All roots used for lower bounds are integer floors, and adding one gives an upper bound.

The values $3.14159265<\pi<3.14159266$ are checked with the identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ and the ten-term alternating sums with first omitted terms. The identity follows by the tangent addition law and the quadrant. The table for `acoslo` uses a mesh of $10^{-4}$ radians below the lower bound on $\pi$. The Taylor polynomial for cosine through degree 18 is a lower bound here by the alternating remainder. Rounding this polynomial down and taking the largest mesh angle whose lower cosine is at least the input gives a lower inverse cosine. The script checks the required monotonicity of the table. An upper inverse cosine uses $\pi-\arccos(-x)$.

For overlap $I(x,z,s)$ use the exact disjoint and containment branches. In partial overlap the cutting plane has relative height $b=(s^2+x^2-z^2)/(2sx)$ from the first center in units of $x$. Its cap contributes $x^d$ times
$$
(\arccos b-b\sqrt{1-b^2})/\pi\quad(d=2),\qquad
(1-b)^2(2+b)/4\quad(d=3)
$$
by slicing. Add the term with $x,z$ exchanged. In space the sum simplifies to
$$
 (x+z-s)^2\left(s^2+2s(x+z)-3(x-z)^2\right)/(16s).
$$
In the plane round $b$ up for the lower cap, round the root up for positive $b$ and down otherwise, and use the lower inverse cosine and upper $\pi$. Clip a negative lower result to zero.

### Shell means and angular kernel

Shell knot $j$ uses $\rho_1w_j$ rounded down at scale $U$, defining the exact value of $w_j$. Round the weight's upper radius downward and its lower radius upward, skipping nonpositive weights. The function `lens` returns lower and upper overlaps scaled by $U^d$. For circular segments the upper bound uses the complement at the negated cosine. In space the overlap formula above is rounded down and the upper bound is one unit larger. Subtract an upper overlap at the left endpoint from a lower overlap at the right. Use nonnegative lower means and round the spatial cosines $C,D$ up. The angular numerator uses $A$ rounded down, the conditional denominator uses $\rho_1/2$ rounded up, with conservative inverse cosine rounding in the plane.

In `angular3` evaluate the signed numerator at scale $U^3$, with $q,s$ at scale $U^2$ and $r^2$ at scale $U^4$. For cosine arguments involving division by $r$, round the positive denominator up when rounding a nonnegative ratio down, and down for a negative ratio. Negation gives upper ratios. Use an upper $\Theta$ when $C+q\ge0$ and a lower one otherwise, an upper $\Phi$, and a lower $\Psi$. Round $g$ down by integer square root. Divide the resulting positive part by an upper $2\pi$ to bound the correction. The optional numerical cross-check `check_caps.py` compares this formula to quadrature of the nonnegative integral and to a separate integration of the allowed azimuth.

### Grids, rotations and exposed sets

Divide $[0,1]$ in $\rho$ into $3n$ equal parts and use $n,n,\lfloor 2n/3\rfloor,\lfloor n/3\rfloor,\lfloor n/4\rfloor,\lfloor n/8\rfloor$ parts between successive $t$ knots $0,0.1,0.3,0.75,1.5,4,16$. All subdivision knots are rounded down to the length mesh. Layers above $16$ contribute nonnegatively. Within each rectangle use $m$ equal level intervals, rounding interior knots down. The common rotation costs use upper inverse cosines with cosine thresholds rounded down. Round $\chi,J,\alpha,\ell$ down and $\zeta$ up, using the upper rotation costs inside $J$.

Round the active subinterval endpoints $l,u$ inward. The lower mass $Q_i$ uses the rounded-down starting radius and rounded-down slope increment, since $(v+w)^d-v^d$ increases in each nonnegative argument. Round all cosines of the exclusion caps down. In the $y$ sector at a signed ratio involving $L=\sqrt{1+\rho_0^2}$ in the denominator, round $L$ up for nonnegative numerators and down otherwise. Use the upper angle bound and lower right-angle probability, with $P_d(\rho_1)$ rounded up.

In the $z$ sector the mean angle in turns uses upper endpoints rounded up for the angles, rounding the cosines down. For planar weights round interval endpoints outward and the lower bound for $\pi-\arccos(\rho_1/2)=\arccos(-\rho_1/2)$ down. In space use the cosine addition formula for the enlarged cap, rounding both cosines down and both sines up on the constituent angles in $[0,\pi/2]$. Thus $e_b$ is rounded down in either dimension.

### Rate and exponential

Any positive $h$ in (3) works. To choose it, take one approximate stationary-point step using the uncorrected sum (4) and the raw factors before taking suffix maxima. Start with $h_0=2H_0/\beta$, then put
$$
 \widehat H=H_0+\sum_i(H_{i+1}-H_i)\frac{h_0^3(h_0-2w_i)}{(h_0+w_i)^4},\qquad
 h=\max(0.7h_0,2\widehat H/\beta).
$$
Here $h_0$, the individual summands and the two rate candidates are rounded down at scale $U$. Rounding this heuristic affects only sharpness.

Round each volume lower bound $w_i$ and $k_i^dD_b$ down, using these in the exact rational cube $f$ rounded up at scale $U$. The savings use differences of the actual rounded upper factors. Round radial corrections and all savings down. The effective volume $F$ is bounded above at scale $U^2$ after subtracting the total savings.

Use $S=10^{22}$ for both remaining factors. In (3) replace $\psi$ by $0.422784$ and $F$ by its upper bound. Calling the resulting exponent $v'$, round $\max(0,1+v'/65536)$ down at scale $S$, then square 16 times rounding down each time. This gives a lower bound on $e^{v'}$ by $e^x\ge 1+x$. An integer $d$th root similarly rounds $S h^{-\beta}$ down.

The factor $v^{-1/d}$ for unit ball volume $v$ uses the upper $\pi$ and a floor root. In the plane the remaining angular weight for a $\rho$ interval is bounded below by $P_2(\rho_0)(\rho_1^2-\rho_0^2)$, with $P_2(\rho_0)$ rounded down. In space use the exact weight $(\rho_1^3-\rho_0^3)/2+3(\rho_1^4-\rho_0^4)/16$. Combine the lower bounds with the widths of the $t$ cells, flooring the final answer to 17 places.

## Replay

Run the following with the arithmetic helper `best.py` present. These computations use only the Python standard library. The six arguments are dimension, percentage values of $a,c$, and grid sizes $n,m,q$.

~~~sh
python3 -B triple.py 2 85 75 88 48 3
python3 -B triple.py 3 75 66 100 54 3
~~~

| Dimension | $a$ | $c$ | Rectangles | Lower bound |
|---|---:|---:|---:|---:|
| 2 | .85 | .75 | 78,144 | 0.00405351319507316 |
| 3 | .75 | .66 | 100,800 | 0.00307796637258508 |

The lower bounds are absolute contributions per point. They are the integer field `floor` divided by `denominator` in the corresponding JSON output. On the calculation host the two runs used approximately 417 and 391 seconds of user CPU time, respectively.

### Optional checks

The numerical checks are separate from the certificate.

~~~sh
python3 -B check_triple.py
python3 -B audit_triple.py
python3 -B check_caps.py
~~~

The first uses NumPy and reads `triple2.json` and `triple3.json`. It evaluates the formulas without directed rounding, using cap volumes in either dimension and the equivalent coefficients of individual volumes in (4). It checks that each directed sum is smaller and that the difference is below 0.2%. The observed discrepancies were 0.04797% and 0.00478% rounded upward.

The second uses only the standard library. It checks a finite version of the product argument on 11,664 ordered Bernoulli neighbor instances and the slack inequality against exact minimum matching lengths on 384 finite metric spaces. The third uses NumPy and SciPy. It compares 6,000 angular cases with quadrature, including a direct integration over azimuth in 600 cases. Its reported loss outside the partial branch includes the positive correction deliberately omitted there. It also checks the overlap bounds in 5,000 cases per dimension.
