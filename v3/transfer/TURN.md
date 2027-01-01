# One direction can clear two obstacles

**Johannes Gast · Mathematical supplement · Unrefereed**

Imagine aiming from $z$ at $q$, then turning to reach $w$. We need $q$ and $w$ to stay far enough from *both* $x$ and $y$. Four distance tests are involved. There is a shortcut. Look at the two rays $zq,zw$ and choose one direction between them. Keep that direction far enough from $zx$ and $zy$. The triangle inequality for angles does the rest.

This page proves the angular estimate used in [the lower sum](INTEGRAL.md). The argument works on a circle or a sphere. The sketch is a plane through $z,q,w$. Neither $x$ nor $y$ needs to lie in that plane.

## 1. Two rays, one cap

Use the [payment notation](SHIFT.md). In units of twice the proposed payment, let
$$
 |zx|=u,\qquad |xy|=\rho u,\qquad u<|zy|\le(1+\rho)u .
$$
Choose independent uniform directions for $q-z$ and $w-q$, of lengths $R,S$ with $S<R$. Condition on the angle $\psi$ between those **successive steps**. Then
$$
 L=|zw|=\sqrt{R^2+S^2+2RS\cos\psi},\qquad
 \cos\phi=\frac{R^2+L^2-S^2}{2RL}.
$$
Here $\phi$ is the angle between the **two rays from $z$**. We require $L\ge\max(M,R)$, so $0\le\phi\le\pi/3$. Discard the angles that fail. For either $i=x,y$ we want $|iq|\ge J$ and $|iw|\ge M$, where $J\le R$.

For $s=|zi|$, the cosine rule gives the forbidden directions of $zi$ as caps about the two rays. With angles measured in half turns, put
$$
 X=\frac{1}{\pi}\arcsin\!\left(\min\left(1,
   \min_{u\le s\le(1+\rho)u}\frac{s^2+R^2-J^2}{2sR}\right)\right),
 \qquad
 Y_*=\frac{1}{\pi}\arccos\frac{M}{L}.
$$
The first cap has radius at most $1/2-X$. The second has radius at most $1/2-Y_*$ because
$$
       \frac{s^2+L^2-M^2}{2sL}\ge\frac{\sqrt{L^2-M^2}}{L}.
$$
The two caps fit in a cap of radius $1/2-g$ about an intermediate direction, where
$$
 g=\min\left(X,Y_*,\frac{X+Y_*-\phi/\pi}{2}\right).                 \tag{1}
$$
Indeed, a covering radius must be at least the larger radius, and the sum of its two spare radii must be at least the distance between the centres. These conditions suffice by placing a centre on the shorter arc. They give exactly (1) for the smallest covering cap of these two enlarged caps. If one cap contains the other, use its centre.

By rotational invariance this chosen direction is uniform, conditional on $\psi$ and the fixed triangle. The same choice works for $x$ and $y$. The fraction outside one cap is $1/2+g$ in the plane and $(1+\sin(\pi g))/2$ in space. Moving the cap centre from $zx$ to $zy$ adds at most $\theta/(2\pi)$ to the excluded fraction, where $\theta=\angle xzy$ in radians. In the plane the excluded arc moves by $\theta$. In space condition on the length of the projection of a uniform direction into the plane of rotation. The azimuth is uniform and the excluded part is empty, the whole circle or one arc.

## 2. Average the cost of the second obstacle

Conditional on $\rho$ and $|zy|>u$, let $\beta=\pi-\angle yxz$, so $0\le\beta\le b=\arccos(-\rho/2)$. In the plane $\beta$ is uniform there. In space its density is $\sin\beta/(1+\rho/2)$. We have
$$
 \theta=\arg(1+\rho e^{i\beta})\le\frac{\rho\beta}{1+\rho}.
$$
The derivative $(\rho\cos\beta+\rho^2)/(1+2\rho\cos\beta+\rho^2)$ is largest at zero. The two means of $\beta$ are $b/2$ and $(\sin b+\rho b/2)/(1+\rho/2)$. Both increase with $\rho$ by truncation. For an upper endpoint $P\ge\rho$, use $b(P)/\pi\le1/2+P/6$ by the secant of arcsine and $\sin b(P)\le 1-P^2/8$. Thus $\mathbb E[\theta/(2\pi)]$ is at most
$$
 D_2(P)=\frac{P(3+P)}{24(1+P)},\qquad
 D_3(P)=\frac{P}{(1+P)(2+P)}
 \left(\frac{50}{157}(1-P^2/8)+\frac P2(1/2+P/6)\right).
$$
This is where using the distribution of the triangle improves the estimate over always taking its worst angle.

## 3. Why we can interpolate

Use $F_2(g)=1/2+g$. For $F_3$ take $(1+\sin(\pi g))/2$ on $[0,1/2]$ and $1/2+11g/7$ below zero. This last line lies below the true fraction since $\pi<22/7$. Both functions are increasing and concave on $[-1/2,1/2]$, including at zero. A negative lower estimate is harmless.

For each retained angle use a lower bound for $Y_*$ and an upper bound for $\phi$. Then (1) is a concave nondecreasing function of $X$. So is $F_d(g)$. Average it with nonnegative weights over the retained angles. **Joining tabulated values by straight lines gives a lower bound at every intermediate $X$.** One may round the values down before interpolation. The angular calculation in [turn.hpp](turn.hpp) therefore needs only 17 values for each pair of radial bins.

For each retained bin of mass at least $m$, a valid contribution is $m(F_d(g)-D_d(P))$. When the bracket is negative this follows from nonnegativity, even with a rounded-down mass. Sum over the bins, take the positive part, then include the probability of $|zy|>u$ once. No independence of the four clearance tests has been assumed.

The cap motion estimate continues the [earlier contact calculation](../CONTACTS.md). The choice of an intermediate ray and the interpolation argument were developed with AI tools for this supplement. See [the evidence and credits](../EVIDENCE.md) for the dependencies of the full bound.
