# A shell correction for the original triple integral

## Scope

This replaces the entire earlier bound on the expected **original** triple charge. The endpoint charge is unchanged. An increase in the triple price relative to the original pointwise price can be added separately. The two numerical estimates of the original price must never be added together.

Take dimension $d=2$ or $3$, let $V$ be the volume of its unit ball, and use $(a,b)=(17/20,1/2)$ or $(7/10,13/50)$ respectively. We use the single-linkage and vertex prices in [the planar source](https://github.com/theslyprofessor/c113a-2d-matching-blossom-2026/tree/aaebf662367f8e1c902a04b2ba44d487b261ae1c) and [the spatial source](https://github.com/theslyprofessor/c113b-3d-matching-blossom-2026/tree/e9e4c0421a2faea55eede4c491ec51906156285f).

Write the three points in the unique order with $|xy|=r$, $|xz|=rs$, $1<s$ and $|yz|>rs$. The direction of $z-x$ lies in the angular sector whose cosine with $y-x$ is at most $c_0=1/(2s)$. Ties have zero measure. Set $x=0$ and divide lengths by $r$. The nearest distances for single-linkage triples are $1,1,s$. Bounds on their vertex prices in these units are $1/2,1/2,Y$ with
$$Y=\min(((1+a)s-a)/2,(1+b)s/2).$$
For each normalized price bound $m$ and nearest distance $h$, set
$$
B(m,h)=\max\left(s,2(m+t),\min\left(\frac{2(m+t)}{1-b},\frac{2(m+t)-ah}{1-a}\right)\right).
$$
If the remaining intensity-one Poisson process avoids the balls of normalized radii $X=B(1/2,1)$ at $x,y$ and $Z=B(Y,s)$ at $z$, then the triple is isolated as required and its original charge is at least $rt$. This follows by inverting the original price function. Both radii are nondecreasing in $s,t$ because $2Y-as$ is the minimum of two increasing affine functions.

Let $A$ be the union volume divided by $V$ in these coordinates. For the expected triple price per unit volume, use the layer integral in $rt$ and integrate over the ordered placements of $y,z$ relative to $x$. The void probability is $\exp(-Vr^dA)$. The radial factors are $r^{d-1}dr$, $r^ds^{d-1}ds$ and $r\,dt$, giving $\Gamma(2+1/d)/(d(VA)^{2+1/d})$ after integration in $r$. There is no factorial factor because the labeling is unique. Including both direction measures, the following are lower bounds, where the averages are over the allowed orientation of $z$ and the integrals range over $s\ge1,t\ge0$:
$$
\begin{aligned}
d=2:&\quad\frac{3}{4\pi}\iint 2(\pi-\theta)s\,\mathbb E[A^{-5/2}]\,ds\,dt,\qquad \theta=\arccos c_0,\\
d=3:&\quad \frac{2\Gamma(4/3)}{V^{1/3}}\iint(s^2+s/2)\,\mathbb E[A^{-7/3}]\,ds\,dt.
\end{aligned}
$$
The finite-sample transfer follows by first restricting $s,t,r$ to compact ranges and taking interior anchors, then applying monotone convergence. The same Palm argument with truncation as for the original contribution applies.

## The missing overlap

By convexity, a bound $\mathbb E[A]\le H$ suffices to replace each integrand's expectation by $H^{-2-1/d}$. On a rectangle use the radii at its upper corner, rounded upward. This increases the union for every configuration, so the following steps use only these enlarged balls.

Write $I(R,S,h)$ for normalized two-ball overlap. The normalized union of the enlarged balls equals
$$2X^d+Z^d-I(X,X,1)-I(X,Z,s)-M,$$
where $M$ is the normalized part of the $y,z$ overlap outside the ball at $x$. Use the largest $s$ for the two-ball overlap since it decreases with separation. We lower-bound the angular average of $M$ by spherical shells centered at $x$ with radii from $X$ to $X+1$. For a uniform shell direction at radius $q$, the cap thresholds for membership in the $y,z$ balls are
$$C_1=\frac{q^2+1-X^2}{2q},\qquad C_2=\frac{q^2+s^2-Z^2}{2qs}.$$
Both increase in $q$ because $q\ge X\ge s$. For $C_2$ as a function of $s$ use the larger of the endpoint values, since it is either convex or increasing. Thus the upper shell endpoint and upward rounding shrink both caps. Multiply the following probability lower bounds by each shell's normalized volume, the difference of the $d$th powers of its radii, and sum.

### Plane

Let $\alpha,\beta$ be lower bounds on the angles $\arccos C_1,\arccos C_2$ after clamping the cosines. Here $\alpha\le\pi/2$ and $\beta\le\pi$. Put the shell direction at angle $\phi$ from $y$, and take the $z$ direction at angle $\phi+\psi$. The rectangle $|\phi|\le\alpha, |\psi|\le\beta$ ensures both cap memberships. The remaining condition is $\theta\le|\phi+\psi|\le2\pi-\theta$. The upper condition holds automatically. For a conservative upper threshold $h\ge\theta$, the area with $|\phi+\psi|\ge h$ is
$$ (\alpha+\beta-h)_+^2-(|\alpha-\beta|-h)_+^2.$$
This follows by subtracting the clipped corners of two triangles. Divide by $4\pi(\pi-\theta)$, rounded upward. The code bounds $\theta$ at both ends of the $s$ interval with $\arccos u=\pi-\arccos(-u)$ for upper bounds.

### Space

For the uniform shell direction to be in the first cap has probability $(1-C_1)/2$. For any fixed such direction, the second cap occupies fraction $(1-C_2)/2$ of the sphere. The forbidden directions of $z$ occupy fraction $(1-c_0)/2$. Subtracting these and conditioning on the allowed directions gives the joint lower bound
$$\frac{(1-C_1)(c_0-C_2)_+}{2(1+c_0)}.$$
Clamp $C_2$ below at $-1$. Use $c_0$ rounded down at the upper $s$ endpoint as this expression increases in $c_0$.

A second bound improves the case of small caps. By rotational symmetry we can fix the shell direction $u$ and draw the centre directions $y,z$ independently and uniformly before conditioning. Then $p=u\cdot y,w=u\cdot z$ are independent uniform on $[-1,1]$ and their relative azimuth $\psi$ is independent and uniform. Put $B=\sqrt{(1+2c_0)/3}$. Restrict to $C_1\le p\le B$, $\max(0,C_2)\le w\le B$, and $\cos\psi\le-1/2$. This ensures
$$y\cdot z=pw+\sqrt{1-p^2}\sqrt{1-w^2}\cos\psi\le B^2-(1-B^2)/2=c_0.$$
The azimuth restriction has probability $1/3$. Thus a second conditional lower bound is
$$\frac{(B-C_1)_+(B-\max(0,C_2))_+}{6(1+c_0)}.$$
This also increases with $c_0$, since $(B-v)_+/\sqrt{1+c_0}$ increases for every fixed $v\ge0$. We evaluate at the lower endpoint for $c_0$, rounding $B$ downward. On each shell use the maximum of these two estimates. Both estimates vanish for all subsequent shells once $C_2$ reaches the rounded $B$, as $B\ge c_0$ and the thresholds are nondecreasing. In the plane the analogous early exit follows from the decreasing cap angles.

## Arithmetic

The program is standard Python integer and rational arithmetic. It uses the alternating arctangent series in Machin's identity to enclose $\pi$. A degree-59 Taylor lower polynomial for $e^{-x^3}$ on $[0,11/5]$, integrated exactly, gives a lower bound for $\Gamma(4/3)=\int_0^\infty e^{-x^3}\,dx$. The lower bound 1.1079 for the spatial prefactor follows by cubing.

All scaled lengths have denominator $10^8$. In 2D the degree-18 cosine polynomial lies below cosine on $[0,\pi]$ by its alternating tail. Rounding down again gives a sorted table checked at runtime. Inverting it yields a lower bound on arccosine on a mesh of width $10^{-4}$. The normalized circular segment is $(\arccos u-u\sqrt{1-u^2})/\pi$. The routine rounds the root upward for positive $u$, downward otherwise. Summing the two segment areas gives the pairwise overlap. In 3D the corresponding two spherical caps yield the exact normalized expression
$$(R+S-h)^2\{h^2+2h(R+S)-3(R-S)^2\}/(16h)$$
in the partial-intersection regime. Containment and disjointness are handled separately.

All radius and shell bounds are applied before summing. The angular factors use lower bounds on each cell and the polynomial $s$ weights are integrated exactly. Floor square or cube roots give lower sums for inverse powers. For a scaled upper bound $A_*=10^8 H$ and $U=10^8$, these are the integer roots of $\lfloor U^7/A_*^5\rfloor$ and $\lfloor U^{10}/A_*^7\rfloor$ respectively. Terms outside the $s,t$ grid are discarded by positivity.

## Reproduction

Run `python3 -B test_triples.py` for arithmetic checks, then `python3 -B -O -I -S best.py` and compare the two JSON lines with `best.jsonl`. Each dimension uses 985,600 rectangles in $[1,8]\times[0,5]$, with 40 radial shells per rectangle. The lower bounds for the original triple contribution are $8252544074099/10^{16}$ in the plane and $16737827474143/10^{16}$ in space.

A full replay of both dimensions using this single script reproduced the two rows byte for byte. These are deterministic integer lower bounds, conditional on the mathematical reduction and correct implementation. They are independent of any statistical simulation.
