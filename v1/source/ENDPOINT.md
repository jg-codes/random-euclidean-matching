# Two refinements of the vertex calculation

We use the capped vertex price and limiting inequality in DUAL.md. The final calculation applies the angular refinement in ANGLE.md while keeping the vertex prices fixed. Run `python -B endpoint.py`, `python -B planar.py` and `python -B sphere.py` with python-flint 0.9.0. All displayed decimals used as inputs to the final combination are rounded outward.

## Main term and first moment in both dimensions

Work under the Palm law at the origin with nearest distance R. Scale lengths by R and rotate the nearest point to the unit vector e. With unit ball volume v and u = v R^d, the other points form a Poisson process of intensity u/v on D = {|p|>1}. Weighting by R and dividing by its mean makes u gamma distributed with shape 1+1/d and rate one. We use (a,B)=(17/20,1/2) in dimension two and (7/10,13/50) in dimension three.

For layer x between 0 and B write

$$b=1-x/a,\quad h_s=b+(s-1)/a,\quad m=1+x/(1-a).$$

The layer integral uses $B=2c-1$ and the law weighted by $R$. Since $1\le 2y_0/R\le 1+B$, its mean under that law is one plus the integral of the probability of $2y_0/R\ge 1+x$. In the minimum defining the vertex price, the distinguished neighbor at radius one must have nearest distance at most $b$ in scaled units. Each other point at radius $s$ must have nearest distance at most $h_s$. Above $m$ this holds automatically because the origin is available. Below $m$ the origin alone does not suffice.

A successful layer requires a witness in W = D intersected with the open ball around e of radius b. It also requires no bad points. A bad point y has radius s in (1,m), distance at least h_s from e, and no other random point inside its open ball of radius h_s. Boundaries of measure zero are immaterial. Write E for the witness event and N for the number of bad points. Then

$$P(E,N=0)=P(E)-\mathbb E[1_E N]+\mathbb E[1_E (N-1)_+].$$

In units of half the mean nearest distance the vertex lower bound is

$$1+I_{main}-I_{base}+I_{cut}+I_{repeat}.$$

Here the first two integrals below give the first probability and an upper bound on the subtracted first moment after integrating the layer. The positive overlap correction I_cut in CUT2.md and CUT3.md reduces this first-moment upper bound. For I_repeat the companion PLANAR.md gives a replacement for the inherited planar Bonferroni term. In dimension three use the new estimate below.

Write V_s for the volume of the ball of radius h_s about a point at radius s intersected with D and divided by v. Write W_0=V_1. With w=s-h_s,

$$U_s=w+(1-w^2)/(2s),\quad k_s=1-(1-w^2)/(2sh_s),\quad V_s=h_s^d(1-H_d(k_s))-H_d(U_s),$$

where H is the normalized volume of the cap above the given height in the unit ball,

$$H_2(c)=(\arccos c-c\sqrt{1-c^2})/\pi,\qquad H_3(c)=(2-3c+c^3)/4.$$

The acceptable fraction of directions at radius s is F_s, equal to 1 minus arccos(U_s)/π in the plane and (1+U_s)/2 in space. Poisson insertion and the gamma integral give

$$I_{main}=\int_0^B [1-(1+W_0)^{-1-1/d}]\,dx,$$

$$I_{base}=(d+1)\int_0^B\int_1^m s^{d-1} F_s[(1+V_s)^{-2-1/d}-(1+V_s+W_0)^{-2-1/d}]\,ds\,dx.$$

The latter expression uses the full witness volume instead of its part outside the candidate's forbidden ball. For a fixed eligible direction, call the normalized common volume of the witness and forbidden sets $J$. Then the joint probability of the void and a witness is $e^{-uV_s}-e^{-u(V_s+W_0-J)}$. The insertion contributes $d\cdot u\,s^{d-1}\,ds$ times normalized direction measure. Integrating a factor $u$ against the gamma law gives $(1+1/d)(1+V)^{-2-1/d}$ at Laplace argument $V$. Setting $J=0$ gives precisely the displayed base term. Sections CUT2.md and CUT3.md restore a lower bound on the positive difference.

For quadrature put s=1+xt/(1-a) with t in [0,1], giving w=x(1-t)/a. The integrands are smooth even on the boundary since w lies in [0,B/a], s+h_s>1, and B/a<1. Divide each axis into 100 panels and use Simpson weights (1,4,1)/6 for the average on each panel. For panel width H the error in this average is at most H^4 times the supremum of the absolute fourth derivative divided by 2880. For a rectangle, add these two directional bounds by splitting the tensor error into successive errors and using positivity and unit sum of the averaging weights. In each rectangle Arb evaluates a Taylor series in one coordinate at a time with the constant coefficient enclosing the whole coordinate interval and the other coordinate also enclosing its interval. The fourth coefficient therefore contains the fourth derivative divided by 24. This explains the divisor 120 in the program.

| d | I_main lower | I_base upper |
|---|---:|---:|
| 2 | 0.157733146 | 0.06253597 |
| 3 | 0.08670607416 | 0.0274385655 |

## Extra term in dimension three

Let $C$ be the eligible region $1<|p|<m$ with distance from $e$ at least $h_{|p|}$. This region is disjoint from W. Count ordered pairs of bad points $p,q$ with radii $r<s$ for which p is the first point of the process in C in increasing radial order. This count is at most $(N-1)_+$ since at most one p can qualify. Requiring both points to be bad entails separation at least h_s.

For fixed eligible, separated insertions p,q, require a void in the union L of their two forbidden balls in D and the part of C of radius below r. Neither insertion belongs to W or to the other's forbidden ball. The normalized void volume is at most

$$L_0=V_r+V_s+(r^3-1)(1-b^2/4).$$

Indeed U_s decreases with s since w decreases, w lies in [0,1), and U_s increases in w at fixed s. Thus F_s≤F_1=1−b²/4. The conditional probability of this void and at least one witness is

$$e^{-u|L|/v}(1-e^{-u|W\setminus L|/v})\ \ge\ e^{-uL_0}(1-e^{-uW_0})\frac{|W\setminus L|}{|W|}.$$

This is the chord bound for a concave function. Interpret the ratio as the probability that a uniform auxiliary point z of W lies outside both forbidden balls. The remaining part of L is already disjoint from W.

### Angular estimate

For a uniform direction at radius s, the forbidden cap due to e has cosine threshold U_s=(s²+1−h_s²)/(2s) and area fraction τ_s=(1−U_s)/2. Any excluded point of radius t≥1 yields a cap of at most this angular radius since

$$s^2-h_s^2\le (1-a+x)^2/(1-a^2)\le 0.56^2/0.51<1,$$

by maximizing the quadratic in s, and (s²+t²−h_s²)/(2st) is therefore increasing in t≥1.

Let δ be the angle between e and z. Rotating a cap with threshold U_s from e to the direction of z adds at most

$$\sqrt{1-U_s^2}\,\delta/(2\pi)$$

to its area fraction. To see this, project a uniform direction onto the plane of the two axes. Conditional on its projected length the polar angle is uniform. The accepted cap angles form a single arc or are empty. Rotating the arc adds length at most δ. The arc can be nonempty only when the projected length is at least U_s. Since the coordinate normal to that plane is uniform on [−1,1], the probability of this is the square root above.

At fixed radius t≥1 the angle δ has density proportional to sin δ on [0,D_t], where D_t≤2 arcsin(b/2)≤π b/3. The first inequality follows by increasing t in the cosine threshold for distance b from e and the second by convexity of arcsin on [0,1/2]. Since sin δ divided by δ decreases, the mean is at most the mean under density proportional to δ, namely 2D_t/3. This gives Eδ≤2π b/9.

For fixed z, first choose the direction of p avoiding e and z. Then choose the direction of q avoiding e, z and p. The union bound costs at most one further cap of area τ_s for avoiding p. The two lower bounds for the fractions are positive parts of decreasing affine functions of δ. Their expected product is at least the product of their expectations by nonnegative covariance of two decreasing functions of one random variable. Applying convexity of positive part separately now gives the lower bound

$$A_r B_s,\quad A_r=[1-\tau_r-\sqrt{1-U_r^2}\,b/9]_+,\quad B_s=[1-2\tau_s-\sqrt{1-U_s^2}\,b/9]_+.$$

### Integration

Poisson insertion twice contributes 9u²r²s² dr ds with normalized angular measures. The gamma integral gives 9 times (4/3)(7/3) = 28. Thus with Q=1+L_0,

$$I_{repeat}\ge28\int_0^B\int_1^m\int_1^s r^2s^2 A_r B_s [Q^{-10/3}-(Q+W_0)^{-10/3}]\,dr\,ds\,dx.$$

Use 320 equal x intervals with radial step equal to the x step divided by 1−a. Keep only the triangle up to m at the left endpoint. For upper bounds on each V use the upper radius and lower x, since increasing radius moves the center by less than the increase in h, and decreasing x also increases h. These choices minimize U and maximize τ, the square root and b, so give lower bounds on A and B. Use the upper x for the lower bound on W_0 and the upper bound on 1−b²/4. The inverse power difference decreases in Q and increases in W_0. Integrate r²s² exactly on each radial rectangle, with half the weight on diagonal triangles by symmetry. The resulting lower sum gives

$$I_{repeat}\ge 0.00271388832.$$

This correction counts repeated bad points, while I_cut corrects the expected number of individual bad points. The exact probability identity above is the reason these two gains add.

## Stronger bound on the earlier void in space

The preceding 3D calculation can be sharpened by accounting for the area already covered by the exclusion ball of p. With α = arccos(1−b²/2) we have α≤π/3. On every sphere of radius t between 1 and r, the forbidden ball about p contains the angular cap of radius α around the direction of p. In fact (r²+t²−h_r²)/(2rt) increases in t≥1 by the quadratic bound above, so it is at most 1−h_r²/(2r²)≤1−b²/2. Also, C excludes at least the cap of radius α around e since U_t≤U_1. The two axes are separated by an angle β≥α by the condition on p.

At least half of the cap about p lies outside the cap about e. Write ρ≤α for the angle from the axis of p and φ for the azimuth measured from the direction toward e. For cos φ≤0, the cosine of the angle to e satisfies

$$\cos\rho\cos\beta+\sin\rho\sin\beta\cos\phi\le \cos\rho\cos\beta\le\cos\alpha.$$

For the last inequality use cos ρ≥0 and cos α≥0, treating negative cos β separately. In the antipodal case the caps are disjoint. Since each cap occupies fraction b²/4, the area remaining in C outside the two forbidden balls is at most the fraction 1−3b²/8. Hence the stronger bound is

$$L_0=V_r+V_s+(r^3-1)(1-3b^2/8).$$

With this replacement alone, retaining 320 intervals, the intermediate 3D lower bound is

$$I_{repeat}\ge 0.00277447621.$$

The final computation replaces this intermediate value by the result in ANGLE.md. The earlier unrefined angular estimate and the less restrictive void estimate at 320 intervals are reproduced by `double.py`. The 160-interval variant is checked separately in `check_pair.py`.
