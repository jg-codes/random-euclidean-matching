# Counting pairs whose inner point is the first bad point

This replaces the entire repeat term in ENDPOINT.md. It uses the two prices and Palm limit of DUAL.md, with the parameters used by the corresponding vertex and triple calculations. The other vertex terms are unchanged. In normalized coordinates use volume divided by the unit ball volume. Angles in the planar formulas are in **turns** unless explicitly indicated. All angular probabilities are for independent uniform directions before imposing any tests.

## 1. The probability to bound

Recall the tagged nearest point $e$ at unit distance and the independent Poisson process on $D=\{|y|>1\}$ with intensity $u$ per unit of normalized volume. In the law weighted by the nearest distance, $u$ is gamma with shape $1+1/d$ and rate one. At layer $0<x<B=2c-1$ write

$$
 b=1-x/a,\qquad h_t=b+(t-1)/a,\qquad w_t=t-h_t,\qquad m=1+x/(1-a).
$$

A point of radius $t\in(1,m)$ is eligible when its distance from $e$ is at least $h_t$. It is bad when eligible and its ball of radius $h_t$ has no other Poisson point. With $W$ denoting both $B(e,b)\cap D$ and its normalized volume, success requires a point of $W$ and no bad point. The witness region $W$ is disjoint from the eligible set.

If there are $N$ bad points, the number of pairs of bad points with radii $r<s$ whose inner member comes first **among bad points** is $(N-1)_+$. Insert the pair at $P,Q'$ with these radii. Require eligibility, separation at least $h_s$ and a void in
$$F=(B(P,h_r)\cup B(Q',h_s))\cap D.$$
Write $G$ for earlier eligible locations $1<|y|<r$ outside $F$. For $y\in G$ define
$$V_y=|B(y,h_{|y|})\cap\{|z|>|y|\}\setminus F|.$$
Put $T=|W\setminus F|/W$. The probability of the void, a witness and no earlier bad point is at least

$$
 (1-e^{-uWT})\exp\left[-u|F|-u\int_G e^{-uV_y}\,dy\right]. \tag{1}
$$

**Proof.** This uses the ordered companion argument also used for the triple sweep. Condition on the void in $F$. Remove the part of $G$ below a varying radius, retaining all other points. In this restricted process require a witness and a neighbor within each retained $G$ point's own radius $h_{|y|}$. With all of $G$ removed the probability is $1-e^{-uWT}$. Insert back thin layers of $G$ from larger radii to smaller ones. Let $p$ be the success probability before one insertion, and $L$ the layer, ending at radius $t_1$. No points in $L$ costs the factor $e^{-u|L|}$. If there is one point $y$ in $L$, look at
$$J=B(y,h_{|y|})\cap\{|z|>t_1\}\setminus F.$$
For the process before insertion, omit tests on points of $G\cap J$, retaining the witness condition. This weaker event has probability at least $p$. Given the configuration off $J$, adding points in $J$ can only help this event. Its joint probability with occupation of $J$ is at least $p(1-e^{-u|J|})$, by comparing to conditioning on $J$ empty. On this joint event, $y$ has a neighbor and every point of $G\cap J$ can use $y$, since $h_t$ increases. Thus the new probability is at least
$$p e^{-u|L|}\left[1+u\int_L (1-e^{-u|J|})\,dy\right].$$
The error $V_y-|J|$ is between zero and the volume of the entire thin spherical layer, which tends uniformly to zero as the mesh tends to zero. The sum of the quadratic remainders in the logarithms is at most $u^2\sum_L |L|^2/2$. Multiply, pass to the limit and restore the void probability. This proves (1).

## 2. Integrating out the intensity

Let $V(R,i,h)$ denote the volume of the ball at radius $i$ with radius $h$ outside the concentric ball of radius $R$ about the origin. Put
$$
 Q=r^d+V(r,r,h_r)+V(r,s,h_s).
$$
Write $M$ for the volume of ineligible locations in $1<|y|<r$ outside $F$, and $O$ for the overlap of the two exclusion balls outside radius $r$. Then $Q=1+|F|+|G|+M+O$ exactly. Put $p=3+1/d$,
$$
 f_j(Q,W)=Q^{-j}-(Q+W)^{-j},\qquad
 \phi(v;Q,W)=1-\frac{f_{p+1}(Q+v,W)}{f_{p+1}(Q,W)}.
$$

We sometimes impose stronger angular tests on the pair, as specified below. Call the resulting event $A_e$. Also require that an independent uniform $z\in W$ avoid $F$ and call the resulting event $A_z$. Let $A=\Pr(A_z)$. After gamma integration the repeat estimate is

$$
 I_{\rm repeat}\ \ge\ (d+1)(2d+1)\int_0^B\!\int_{1<r<s<m}(rs)^{d-1}
 \left[A f_p(Q-\mathcal R,W)+J_2\left(f_p(Q,W)-pW(Q+W)^{-p-1}\right)\right]dr\,ds\,dx, \tag{2}
$$

where one may use any $0\le\mathcal R<Q$ satisfying

$$
 \mathcal R\le F_*(\mathcal R),\qquad F_*(D)=\mathbb E\left[M+O+\int_G\phi(V_y;Q-D,W)dy\mid A_z\right],
 \qquad J_2=\mathbb E[\mathbf1_{A_e}T(1-T)].
$$

For the proof use the elementary inequality, for $0\le T\le1$, $v\ge0$,
$$
 1-e^{-vT}\ge T(1-e^{-v})+T(1-T)[1-(1+v)e^{-v}].
$$
Expand $e^{v(1-T)}$ and use $(1-T)-(1-T)^j\ge T(1-T)$ for $j\ge2$. For the second term drop the nonnegative additions to the exponent in (1), leaving $e^{-u(Q-1)}$. The two insertions give $d^2 u^2(rs)^{d-1}dr\,ds$, so the gamma shape becomes $p$ and the coefficient $(d+1)(2d+1)$. This gives the second term of (2).

For the first term $T$ supplies exactly the uniform-witness test. Put
$$C(u)=M+O+\int_G(1-e^{-uV_y})dy.$$
Conditional on $A_z$, integrate $u$ under the probability law $\nu_D$ proportional to $u^{p-1}e^{-u(Q-D)}(1-e^{-uW})du$, independently of the angles. The mean of $C(u)$ under the $u$-size-biased version of this law is $F_*(D)$ by gamma integration. The angular and intensity integral for this term equals
$$
 A f_p(Q-D,W)\,\mathbb E_{\nu_D,A_z}\exp(u(C(u)-D)).
$$
The expectation is at least $1+\mathbb E_{\nu_D}u\,(F_*(D)-D)$, hence at least one whenever $D\le F_*(D)$. All integrals are finite since $C(u)\le Q-1$.

The function $\phi$ is increasing and concave in $v$, vanishes at zero and decreases in $Q,W$. For the last property, increasing $Q$ or $W$ tilts the size-biased law toward smaller $u$. Its density ratio is proportional respectively to $e^{-u\Delta Q}$ or $(1-e^{-uW'})/(1-e^{-uW})$ with $W'>W$, both decreasing.

## 3. Geometry and angular integrals

For a ball of radius $i-w$ whose center is at distance $i$ from the origin, define
$$
 g(t,i,w)=\min\{1,w/t+(t^2-w^2)/(2it)\}.
$$
This is the cosine of the forbidden half-angle at radius $t$, with zero angle when the cap is empty. On the ranges used here $t\ge1$, $0\le w<1$, $i\ge1$. The cosine decreases in $i$, increases in $w$ and has its minimum on a $t$ interval by clamping $\sqrt{2iw-w^2}$ to that interval. Its maximum is at an endpoint. In space the quadratic maximum $(1-a+B)^2/(1-a^2)<1$ bounds $2iw_i-w_i^2$ for the actual balls. The code checks $2iw-w^2<1$ also for the extremal balls used to enclose a cell. In space the cosine thus increases in $t\ge1$.

We need the angular mass of two independent directions $p',q'$ with $p'$ in cap $b'$ and $q'$ in cap $c'$ about the same axis and mutual distance at least the angular radius of cap $a'$. Equivalently, fix the axis, integrate $q'$ in cap $c'$ and take the fraction of cap $b'$ about $q'$ outside cap $a'$ about the axis. Rotating to exchange the two centers proves the equivalence.

* In the plane the arguments are half-angles in turns. With $[x]_+=\max(x,0)$ the answer is
$$
 K(a',b',c')=[b'+c'-a']_+^2-[b'-c'-a']_+^2-[c'-b'-a']_+^2.
$$
This is the area of two parts of an angular rectangle cut off by diagonal lines. The half-angles are at most a quarter-turn.
* In space the arguments are cosines. The answer is half of the polar integral in REFINEMENT.md. Explicitly, first add $[a'-b']_+(1-c')/4$ and sort $a',b'$ as $a\le b$. This follows by exchanging the two caps and subtracting their areas. For the remaining term put $q=ab$, $R=\sqrt{(1-a^2)(1-b^2)}$, $c=c'$. The result is zero if $c\ge q+R$, and $(a-c)(1-b)/4$ if $c\le q-R$ (the omitted directions give disjoint caps). Otherwise set
$$
 u=(c-q)/R,\quad \theta=\arccos u,\quad z=R\sqrt{1-u^2},\quad
 X=\arccos\frac{(1-q)u-R}{1-c},\qquad Y=\arccos\frac{(1+q)u+R}{1+c}.
$$
The remaining term equals
$$
 \frac{(1+c)(a+b)Y-(1-c)(b-a)X+2(z-(c+q)\theta)}{8\pi}.
$$
For verification, let $H(d)$ be the intersection fraction of caps $a,b$ with cosine $d$ between axes. In partial overlap $H'(d)=\sqrt{R^2-(d-q)^2}/(2\pi(1-d^2))$. Indeed, move the first axis through angular distance $d\theta$ away from the second. Its circular boundary at azimuth $\psi$ measured toward the second moves with signed normal velocity $-\cos\psi$. Only the arc satisfying $\sqrt{(1-a^2)(1-d^2)}\cos\psi>b-ad$ contributes. Integrating the velocity over this arc with line element $\sqrt{1-a^2}d\psi$, dividing by $4\pi$ and by $-\sin\theta$ gives the derivative. Integrate $((1-b)/2-H(d))/2$ from $c$ to one by parts. Substitution $d=q+R\cos t$ gives the displayed expression. The derivative also shows $H$ is nondecreasing. At unresolved branches the program can use zero below and $(1-b')(1-c')/4$ above.

For $i=r,s$ let $\alpha_i$ be the largest forbidden half-angle over $t\ge1$. Set $\tau_i$ to its angular fraction. In space this cap is the one at $t=1$. In the plane we require this possibly larger cap about $e$ to be avoided. Write $\beta_i(t)$ for the half-angle at radius $t$. Given $z$ of radius $t$ and angle $\delta$ from $e$, let $m_i(z)$ be the additional excluded fraction due to the cap of radius $\beta_i(t)$ about $z$ beyond the cap about $e$. Its mean is $L_i$. In the plane
$$m_i(z)=[\delta-\alpha_i+\beta_i(t)]_+.$$
Indeed $\delta\le\alpha_0=\arccos(1-b^2/2)/(2\pi)\le\alpha_r\le\alpha_s$ in turns. The last two inequalities follow by ball inclusion along a fixed ray. In both dimensions the blocked proportion $j_i$ of $W$ for a fixed center direction avoiding the $e$ cap satisfies $j_i\le1/2$. At each witness radius the azimuthal half facing away from the center stays out of its cap because $\beta_i(t)\le\alpha_i\le\pi/2$ in radians.

The code encloses $L_i$ between $L_i^-$ and $L_i^+$. In either dimension the radial integral is
$$
 L_i=W^{-1}\int_1^{1+b} K(\alpha_i,\beta_i(t),D(t))\,d(t^d),\qquad
 \cos D(t)=\frac{1+t^2-b^2}{2t}
$$
where arguments of $K$ take the indicated dimension's convention. For the planar case $K=[D-\alpha_i+\beta_i]_+^2$. The upper sum uses the largest $b$, smallest $W$, left $D$, largest $\beta_i$ on each shell and smallest $\alpha_i$. In the planar upper sum replace a negative lower bound on $\alpha_i-\beta_i$ by zero. The lower sum reverses all choices, uses right $D$ and drops the last shell. Angular extrema use the preceding monotonicities. Use $k$ equal radial shells.

## 4. The angular factors in (2)

In either dimension let $\gamma$ be the imposed angular gap between pair directions and $K_0$ its cap fraction. The event $A_e$ calls for the $e$ exclusions of half-angles $\alpha_r,\alpha_s$ and this gap. It follows that
$$
 J_2\ge\left[\tfrac12\{ L_r^-[1-\tau_s-K_0]_++L_s^-[1-\tau_r-K_0]_+\}-2L_r^+L_s^+\right]_+. \tag{3}
$$
In fact the total blocked proportion lies between $\max(j_r,j_s)$ and $j_r+j_s$, so its product with its complement is at least $(j_r+j_s)/2-2j_rj_s$. Check the two endpoints by concavity, using $j_i\le1/2$. Integrating one blocked proportion times the $e$ test on its own direction gives $L_i$. The remaining direction passes its $e$ and gap tests with probability at least $[1-\tau_j-K_0]_+$. For the subtracted product ignore the gap and use independence of directions. In (3) use upper bounds for $\tau_i,K_0$.

### Plane

Take $\gamma=\beta_s(r)$ on cells where the inequality $\gamma\ge\alpha_s-\alpha_r+\alpha_0$ is certified, and $\gamma=\alpha_s$ otherwise. Both choices ensure the true mutual exclusion and the stated inequality. Reflect the witness to the positive side of $e$. Direction $i$ must be in $[\alpha_i+m_i,1-\alpha_i]$. In either order $i,j$ take the left endpoint for $i$, the right endpoint for $j$ and impose a gap of at least $\gamma$ in between. The other endpoints follow from the certified inequality and $m_i\le\alpha_0$. The wraparound gap follows from $\alpha_r+\alpha_s\ge\gamma$. The two triangles therefore give
$$
 A=\tfrac12\sum_{i=r,s}\mathbb E[1-\alpha_r-\alpha_s-\gamma-m_i]_+^2\ge
 [1-\alpha_r-\alpha_s-\gamma-(L_r^++L_s^+)/2]_+^2. \tag{4}
$$
Let $l$ be the square root of the right side evaluated using upper half-angles on a cell, and $L$ an upper bound on $1-\alpha_r-\alpha_s-\gamma$. The computation checks $l>0$.

### Space

Here $a_i=\cos\alpha_i$ and $g=\cos\gamma=g(r,s,w_s)$, using $g$ also for the cosine function with three arguments. Let
$$
 H_*(a,g,\mu)=\frac{(1-a-2\mu)(1-g)}4+K(a,g,1-2\mu).
$$
This is the integral of the intersection fraction $H$ of two caps with cosines $a,g$ over the direction of the second center, restricted to the fraction $1-\mu$ farthest from the first. Indeed its unrestricted integral is $(1-a)(1-g)/4$ and the removed part is $\mu(1-g)/2-K(a,g,1-2\mu)$. It decreases with each argument and is convex in $\mu$ because $H$ decreases with the distance between centers.

Choose the outer direction first. The inner acceptance fraction is at least $1-\tau_r-m_r-K_0$ plus the overlap of its $e$ cap and the gap cap. The overlap integral is smallest when the allowed outer directions are farthest from $e$. Thus
$$
 A\ge U_1U_2+H_*(a_r,g,\tau_s+L_s^+),\qquad
 U_1=(1+a_s)/2-L_s^+,\qquad U_2=(a_r+g)/2-L_r^+. \tag{5}
$$
Indeed, the two additional losses $m_i$ have nonnegative covariance. At fixed witness radius $t$ write $\cos\delta=1-U(1-\cos D(t))$ for an independent uniform $U$. Both losses increase with $U$ and decrease with $t$, by cap inclusion and the monotonicity of $H$. Apply the one-dimensional covariance inequality to each coordinate. Jensen gives the overlap term. The program checks $U_1,U_2>0$. Use the smallest factors and smallest guaranteed overlap in (5) for $A_-$, a pointwise lower bound for $A$. For an upper bound $A_+$ first ignore the witness. The formula with both $L_i^+$ set to zero is then exact. Use the smallest caps and gap, maximizing the acceptance event. From this upper bound subtract
$$
 \max_{(i,j)=(r,s),(s,r)} L_i^-[1-\tau_j^+-K_0^+]_+.
$$
This is safe since either term lower bounds the mass passing $A_e$ but losing the witness to the exclusion of one specified center, as in (3).

## 5. A lower bound usable for $\mathcal R$

To enclose the geometry, use the larger endpoint balls for exclusion and smaller endpoint balls when guaranteeing occupation. More precisely, for $i\in[i_-,i_+]$, $w_i\in[w_-,w_+]$, a cap at any fixed radius has largest half-angle using $(i_+,w_-)$ and smallest using $(i_-,w_+)$. The corresponding balls enclose and are enclosed by all actual balls, by inclusion on a ray.

### Earlier region

Divide $[1,r_-]$ into $g_{\rm steps}$ equal intervals $[y,Y]$. Write $b_-$ for the smaller witness radius, $h=b_-+(y-1)/a$. For each center $i$ forbid a cap of fraction $k_i$ on **all** earlier directions of this interval. In the plane take the upper $\alpha_i$, in space take the enlarged cap at radius $y$. Directions avoiding both ensure that the earlier location of radius $t\in[y,Y]$ is outside $F$.

A cap about $e$ of half-angle $\xi$ with cosine $g(1,y,y-h)$ is ineligible throughout this interval by inclusion of the candidate balls. Denote its fraction by $k_e$. Let $m_*$ lower bound the mean fraction of directions in that cap and outside the **actual** $F$, conditional on $A_z$. The stronger earlier-direction exclusions are needed only in the companion-volume calculation below.

* In the plane use $m_*=2\xi[1-\xi/(2l)]_+^2$ in turns. To avoid the actual $F$ at an additional uniform direction in this cap, shorten each triangle of (4) by the absolute angular offset $\eta$ of that direction, at the end on its side of $e$. This suffices since the actual half-angles at radius $t$ are at most the $\alpha_i$ and the same extra length is imposed on both direction intervals on that side. The gap condition is unchanged. For the random nonnegative triangle width $Z$ after averaging over order and witness, $\mathbb E Z^2=A$. Convexity of $x\mapsto[\sqrt{x}-\eta]_+^2$ gives $\mathbb E[Z-\eta]_+^2\ge[\sqrt A-\eta]_+^2$. Apply Jensen to $\eta$, whose mean is $\xi/2$, and divide by $A$.
* In space let $a_i^+$ be the upper cosine of the $e$ cap for direction $i$. Use
$$
 E_i=K(a_i^+,1-2k_i,1-2k_e)/k_e,\qquad
 m_*=k_e\left[1-\frac{E_r(1+a_s^+)+E_s(1+a_r^+)}{2A_-}\right]_+ .
$$
For an earlier direction sampled from the ineligible cap, the probability of hitting the $i$ exclusion under the $e$ test on that center is at most $E_i$. For the other center keep its $e$ test only. The union bound and division by $A$ prove the formula.

For a direction $p'$ avoiding the center caps, consider the auxiliary ball $B(yp',h)$ outside radius $y$, with normalized volume $v_0=V(y,y,h)$. Dilate it about the origin by $t/y$ to obtain a subset of $B(tp',h_t)$ outside radius $t$. This works because $h_t/t$ is increasing and $h\le h_y$. A companion in this set works unless it lies in $F$. The following calculation gives a lower bound $D_*$ on the mean fraction of volume remaining, counting zero for directions failing the two center tests and averaging over **all** earlier directions.

Initially take $1-k_r-k_s$ plus a lower bound for the mean intersection fraction of those two forbidden caps, conditional on $A_z$. Use the overlap calculation at the end of this section with exactly these cap sizes. Divide the auxiliary ball's radii from $y$ to $y+h$ into $j_{\rm steps}$ equal shells $[u,v]$. Their volumes are $\Delta V=V(u,y,h)-V(v,y,h)$ with terminal value zero. Let $b_u$ denote the cap of the auxiliary ball at radius $u$, and $|b_u|$ its angular fraction. For each center $i$ let $c_i$ denote a cap covering that center's exclusion on every dilated shell radius. In space take the enlarged cap at $u$, in the plane take the maximum over $[u,vY/y]$. These caps are contained in the respective earlier-direction exclusions, of sizes $k_i$. Subtract, for each shell and center,
$$
 \frac{\Delta V}{v_0}\frac{K(a_i,b_u,c_i)}{|b_u|}, \tag{6}
$$
where $a_i$ denotes the cap with fraction $k_i$ and $K$ uses half-angles or cosines as before.

To see (6), draw an earlier direction uniformly and then a companion direction uniformly in its cap on a shell. The joint law is unchanged on exchanging those two directions, by rotational symmetry. Ignoring the other center, the loss is at most the probability that the companion direction is in $c_i$ while the earlier direction is outside $a_i$. For a fixed companion direction in $c_i$, spreading the earlier direction uniformly on a larger concentric cap can only increase the chance to leave $a_i$. In fact at center separation $\theta$ within $a_i$ of radius $\alpha\le\pi/2$, a displacement of angle $\lambda$ stays inside if the azimuth cosine toward the axis is at least
$$
 (\cos\alpha-\cos\theta\cos\lambda)/(\sin\theta\sin\lambda).
$$
This threshold increases with $\lambda$ since $\cos\theta\ge\cos\alpha\ge0$. Use the limiting cases at zero and the two azimuth signs in the plane. The auxiliary cap is largest at $u$, proving (6).

For an input $D\ge0$ let $Q_+,W_+$ bound $Q,W$ from above on the cell. We require $D<Q$ throughout the cell. Put
$$
 f_*=\tfrac12\left(\phi(v_0;Q_+-D,W_+)+\phi((Y/y)^d v_0;Q_+-D,W_+)\right),
$$
where $d$ denotes dimension. Add to the lower bound on $F_*(D)$ the quantity
$$
 (Y^d-y^d)\{m_*+f_*[D_*-m_*]_+\}. \tag{7}
$$
Indeed, the surviving fraction of the dilated auxiliary volume on an eligible direction contributes at least that fraction times $\phi((t/y)^d v_0;Q_+-D,W_+)$ by concavity. Every ineligible direction outside $F$ contributes one through $M$, so it can also be counted with this fraction plus the unused part of one. This gives both $m_*$ and $(1-f)m_*+f D_*$ as lower bounds, where $f$ is the factor at $t$. Integrating with respect to $t^d$ and using the chord for concavity gives (7).

### Overlap outside radius $r$

Use equal radial shells between $r_+$ and $2r_--w_{r,+}$ if the upper limit is larger. On each shell let $a,b$ refer to the **smallest** guaranteed exclusion caps of the two centers. These use either the right endpoint in space or the smaller half-angle at the two endpoints in the plane. Multiply the following fraction by the normalized shell volume and add.

In space the fraction is
$$
 K(g_-,b,a)\,\frac{[1-\tau_r^+-\tau_s^+-L_r^+-L_s^+]_+}{A_+}.
$$
The angular integral $K$ imposes both caps on a uniform overlap direction and the largest gap on the center directions. Before the $e,z$ tests these two center directions are still individually uniform by rotational invariance. The union bound supplies the numerator. The $+$ on $\tau_i$ means an upper area fraction and $g_-$ the lower gap cosine.

In the plane, given witness and order and conditional on passing the angular tests, the forward difference of the center angles has distribution $\gamma+ZV$ where $V$ has density $2(1-v)$ on $[0,1]$ and $Z$ is the triangle width. Bound the difference above by $\gamma_++LV$ with the larger gap and width. The ordinary line overlap of the two angle intervals decreases with their separation and lower bounds circular overlap. Its expected fraction is therefore at least
$$
 H(a+b-\gamma_+,L)-H(|a-b|-\gamma_+,L),
$$
where $H(t,L)=\mathbb E[t-LV]_+=u^2(1-u/(3L))/L+[t-L]_+$ and $u=\min(L,[t]_+)$. The final shell gives zero and is omitted.

### Repeating the change of gamma rate

For a fixed cell let $L(D)$ denote the full sum of (7) and the overlap outside $r$. It is a nonnegative nondecreasing function of $D$ because only the factors $f_*$ vary. All cap bounds and the fractions multiplying $f_*$ stay fixed. By the preceding arguments $L(D)\le F_*(D)$ at every point of the cell. Start at $D_0=0$ and use $D_{j+1}=L(D_j)$. Then
$$D_j\le D_{j+1}\le F_*(D_j)\le Q-1.$$
This holds inductively by monotonicity and the bound on $C(u)$. Consequently $D_j$ may be used for $\mathcal R$ in (2) at every iteration. The printed results are successive replacements of a single term. Use the last result once.

## 6. Cell averages using Jensen and range bounds

Transform the ordered radii to $r=1+x\rho/(1-a)$ and $s=1+x\sigma/(1-a)$, $0\le\rho\le\sigma\le1$. Then $w_r=x(1-\rho)/a$, similarly for $s$. Use $n$ equal intervals for $x$, and the knots $j(m+j)/(2m^2)$ for both transformed radii, $0\le j\le m$ with $m$ here the radial grid size. Use every rectangle or diagonal triangle. Each cell has the product law of $x$ with density proportional to $x^2$ on $[x_0,x_1]$ and a uniform point in that rectangle or triangle. Means are
$$
 \bar x=\frac{3(x_1^4-x_0^4)}{4(x_1^3-x_0^3)},\qquad
 \bar r=1+\bar x\bar\rho/(1-a),\qquad
 \overline{w_r}=\bar x(1-\bar\rho)/a
$$
and similarly for $s$. Use coordinate midpoints, or the two trisection points for the ordered coordinates in a triangle. Ranges of $i,w_i$ use the monotone endpoints in the transformed coordinates.

Use the following elementary estimates for nonnegative variables $Y\in[l,h]$, $Z\in[b,B]$ with positive denominators.

1. The mean log has lower bound $\operatorname{Log}(l,\bar Y,h)$ given by evaluating the secant of $\log$ at $\bar Y$. A lower bound on $\bar Y$ suffices. For equal endpoints use the log there. Upper mean squares and cubes use the same secant rule with the corresponding convex power.
2. Write $\operatorname{Per}(Y,Z)$ for the upper bound $(p+q)\bar Y-pq\bar Z$ on $\mathbb E(Y^2/Z)$, where $p=l/B$, $q=h/b$. This follows by expanding $(Y/Z-p)(q-Y/Z)\ge0$. Use an upper mean for $Y$ and a lower mean for $Z$ as necessary.
3. By Cauchy–Schwarz and the variance bound by one quarter of squared range, $|\operatorname{Cov}(Y,Z)|\le(h-l)(B-b)/4$. Thus $\operatorname{Rat}(Y,Z)=\bar Y/\bar Z-(h-l)(B-b)/(4\bar Z^2)$ lower bounds $\mathbb E(Y/Z)$ by the tangent to the reciprocal at $\bar Z$.

Use these bounds on the **unclipped** mean cosines at the two center tests and the gap, which agree with the mean cosines because the actual balls meet the relevant spheres:
$$
 C_i=\overline{w_i}+\tfrac12(1/\bar i-\operatorname{Per}(w_i,i)),\qquad
 C_g=\operatorname{Rat}(w_s,r)+\tfrac12(\operatorname{Rat}(r,s)-\operatorname{Per}(w_s,rs)).
$$
The mean of $rs$ in the last expression uses the covariance bound. For space these lower bounds give lower means of the factors $U_1,U_2$ in (5). Use the Log rule for each factor. Add $\log(1+H_{*,\min}/(U_{1,\max}U_{2,\max}))$ to lower bound the mean log of $A$.

In the plane the cosine of $\alpha_i$ is the cosine at radius one less
$$
 [\sqrt{2iw_i-w_i^2}-1]_+^2/(2i).
$$
Subtract an upper bound on this expression from $C_i$, using upper $i,w_i$ in the numerator and lower $i$ in the denominator. The inverse cosine is decreasing and concave on $[0,1]$. Thus applying it to the resulting lower bound and dividing by $2\pi$ upper bounds the mean $\alpha_i$. The mean gap uses $C_g$ the same way when the true gap is used, otherwise use the mean bound for $\alpha_s$. Apply twice the Log rule to the base of the square in (4).

### Mean void volume

For a pointwise upper bound $Q_+$ use the enlarged balls at $(i_+,w_-)$ and the larger shell radius $r_+$. Increasing the shell radius at fixed balls cannot decrease the sum defining $Q$ since each exclusion covers at most a hemisphere on each shell. The upper and lower bounds on $W$ use the larger and smaller witness radii. Its mean is at least the value at the mean radius and at most the secant at that radius since $W$ is convex. In space $W=b^3(8+3b)/16$. In the plane $W'(b)=2b(1-\arccos(b/2)/\pi)$ is increasing.

In space the overlap formula gives
$$
 V(R,i,h)=h^3-\frac{(R+h-i)^2(i^2+2i(R+h)-3(R-h)^2)}{16i}.
$$
Substituting and expanding,
$$
 Q=h_r^3+h_s^3+\frac{3r^2(w_r+w_s)-w_r^3-w_s^3}{4}
 +\frac3{16}\left(\frac{(r^2-w_r^2)^2}{r}+\frac{(r^2-w_s^2)^2}{s}\right).
$$
For an upper mean $\widehat Q$, apply the secant rule to the positive cubes and $r^2$, the covariance bound to $r^2(w_r+w_s)$, Jensen to the subtracted cubes and squares, and Per to the two final terms. The range for $h_r=1+x(\rho/(1-a)-1)/a$ uses extrema at the rectangle corners, similarly for $h_s$.

In the plane write $\theta,\psi$ in radians, with
$$
 \cos\theta=(R^2+i^2-h^2)/(2Ri),\qquad
 \cos\psi=1-(R^2-(i-h)^2)/(2ih).
$$
Then $V=h^2-(R^2\theta+h^2\psi-Ri\sin\theta)/\pi$ and its partials with respect to $R,i,h$ are
$$
 -2R\theta/\pi,\qquad 2R\sin\theta/\pi,\qquad 2h(1-\psi/\pi).
$$
In this mean-volume calculation the intersections are proper, with $R\le i$ and $0<h\le i$. The same volume formula also applies in the separate radial shell calculations with $i<R<i+h$, allowing $\psi>\pi/2$ and taking zero volume at outer tangency. For an upper mean use the volume at the three means plus one quarter the sum, over the three coordinates, of the coordinate range times the corresponding partial-derivative range. Indeed, integrate the gradient along the segment from the mean and subtract the constant midpoint of each derivative interval, which contributes zero in expectation. Each coordinate has mean absolute deviation at most half its range. Bounds for $\theta$ use the cosine monotonicities above and bounds for $\psi$ use interval endpoints in the displayed formula with cosine at least zero. The same bounds hold along the segments. Use the secant upper mean for the $r^2$ term of $Q$.

### Final lower sum

Let $D_-$ be the last iterate from Section 5, $q=\widehat Q-D_-$, and $W_u$ the upper mean of $W$. Write $L_*$ for our lower bound on the mean of
$$\log W+(d-1)(\log r+\log s)+\log A.$$
Use the Log rule on the first three variables and the preceding angular rules on the last one. The main term of (2) including $(rs)^{d-1}$ has cell average at least
$$e^{L_*}f_p(q,W_u)/W_u.$$
Indeed $f_p(Q-\mathcal R,W)=pW\int_0^1(Q-\mathcal R+vW)^{-p-1}dv$. Apply Jensen to the jointly convex function $(t,y)\mapsto\exp(t-(p+1)\log y)$ for each $v$, increasing in $t$ and decreasing in $y$. This is why the mean bounds suffice without independence of the factors. Add the second term with (3), the lower radii, $Q_+$ and $W_-$ since the integrated correction decreases in $Q$ and increases in $W$. Multiply the result by
$$
 \frac{(d+1)(2d+1)(x_1^3-x_0^3)}{3(1-a)^2}
 \times\text{area of the transformed rectangle or triangle}.
$$

## 7. Replay

In the inner pair loops, `r,R` and `s,S` are radius ranges, while `u,U` and `v,V` are ranges of $w_r,w_s$. For each angular pair such as `cr,Cr`, the first variable describes the larger exclusion, the second the smaller one. They are half-angles in turns in the planar code and cosines in the spatial code. The program variables `Q` and `Qu` denote the upper mean and pointwise upper bound on the void argument, respectively. All inputs to the directed sum are integers or enclosed real numbers. Timing output is informational.

Use Python with python-flint 0.9.0. Both files must be present in the same directory. The programs use 96-bit Arb real-ball arithmetic. Branches uncertain at cap tangencies in the spatial calculation use conservative fallbacks as specified above. The scripts check positivity of the angular factors, adjusted void arguments and finiteness of the sums. The parameters in order are the numbers of layer intervals, radial intervals, witness shells, earlier-point shells, overlap shells and companion shells. Optional trailing integers specify $100a,100B$ and the number of rate iterations (default two).

~~~sh
python3 -B tilted2.py 104 96 96 10 16 2
python3 -B tilted3.py 100 88 96 10 16 2
~~~

For a short run replace the six grid sizes by `20 20 20 4 6 2` in either command. The two-iteration lower bounds on that short grid are $0.00812107679002$ and $0.00662353723708$. The optional NumPy checks in `check_tilted.py` test the cap formulas, finite Poisson examples, the gamma iteration and geometric estimates. The diagnostic tolerances supply no inputs to the directed certificate.

The full grids give the following directed lower bounds. The second column includes the common earlier-cap overlap. The third uses the same geometry after another change of gamma rate.

| Dimension | One iteration | Two iterations |
|---|---:|---:|
| 2 | 0.00965000286832 | 0.00966438182968 |
| 3 | 0.00736094224444 | 0.00738126068228 |
