# Integrating the vertex price

We use the capped vertex price and limiting inequality of [DUAL.md](DUAL.md). All decimal inputs to the final sum are rounded outward.

## Main term and first moment in both dimensions

Work under the Palm law at the origin with nearest distance R. Scale lengths by R and rotate the nearest point to the unit vector e. With unit ball volume v and u = v R^d, the other points form a Poisson process of intensity u/v on D = {|p|>1}. Weighting by R and dividing by its mean makes u gamma distributed with shape 1+1/d and rate one. We use (a,B)=(17/20,1/2) in dimension two and (3/4,8/25) in dimension three.

For layer x between 0 and B write

$$b=1-x/a,\quad h_s=b+(s-1)/a,\quad m=1+x/(1-a).$$

The layer integral uses $B=2c-1$ and the law weighted by $R$. Since $1\le 2y_0/R\le 1+B$, its mean under that law is one plus the integral of the probability of $2y_0/R\ge 1+x$. In the minimum defining the vertex price, the distinguished neighbor at radius one must have nearest distance at most $b$ in scaled units. Each other point at radius $s$ must have nearest distance at most $h_s$. Above $m$ this holds automatically because the origin is available. Below $m$ the origin alone does not suffice.

A successful layer requires a witness in W = D intersected with the open ball around e of radius b. It also requires no bad points. A bad point y has radius s in (1,m), distance at least h_s from e, and no other random point inside its open ball of radius h_s. Boundaries of measure zero are immaterial. Write E for the witness event and N for the number of bad points. Then

$$P(E,N=0)=P(E)-\mathbb E[1_E N]+\mathbb E[1_E (N-1)_+].$$

In units of half the mean nearest distance the vertex lower bound is

$$1+I_{main}-I_{base}+I_{cut}+I_{repeat}.$$

Here the first two integrals below give the first probability and an upper bound on the subtracted first moment after integrating the layer. The positive overlap correction in [CUT_MOMENTS.md](CUT_MOMENTS.md) and [REFINEMENT.md](REFINEMENT.md) reduces the first-moment subtraction. The repeat contribution is a different term of the identity.

Write V_s for the volume of the ball of radius h_s about a point at radius s intersected with D and divided by v. Write W_0=V_1. With w=s-h_s,

$$U_s=w+(1-w^2)/(2s),\quad k_s=1-(1-w^2)/(2sh_s),\quad V_s=h_s^d(1-H_d(k_s))-H_d(U_s),$$

where H is the normalized volume of the cap above the given height in the unit ball,

$$H_2(c)=(\arccos c-c\sqrt{1-c^2})/\pi,\qquad H_3(c)=(2-3c+c^3)/4.$$

The acceptable fraction of directions at radius s is F_s, equal to 1 minus arccos(U_s)/π in the plane and (1+U_s)/2 in space. Poisson insertion and the gamma integral give

$$I_{main}=\int_0^B [1-(1+W_0)^{-1-1/d}]\,dx,$$

$$I_{base}=(d+1)\int_0^B\int_1^m s^{d-1} F_s[(1+V_s)^{-2-1/d}-(1+V_s+W_0)^{-2-1/d}]\,ds\,dx.$$

The latter expression uses the full witness volume instead of its part outside the candidate's forbidden ball. For a fixed eligible direction, call the normalized common volume of the witness and forbidden sets $J$. Then the joint probability of the void and a witness is $e^{-uV_s}-e^{-u(V_s+W_0-J)}$. The insertion contributes $d\cdot u\,s^{d-1}\,ds$ times normalized direction measure. Integrating a factor $u$ against the gamma law gives $(1+1/d)(1+V)^{-2-1/d}$ at Laplace argument $V$. Setting $J=0$ gives precisely the displayed base term. The overlap sections restore a lower bound on the positive difference.

For quadrature put s=1+xt/(1-a) with t in [0,1], giving w=x(1-t)/a. The integrands are smooth even on the boundary since w lies in [0,B/a], s+h_s>1, and B/a<1. Divide each axis into 100 panels in the plane and 120 in space and use Simpson weights (1,4,1)/6 for the average on each panel. For panel width H the error in this average is at most H^4 times the supremum of the absolute fourth derivative divided by 2880. For a rectangle, add these two directional bounds by splitting the tensor error into successive errors and using positivity and unit sum of the averaging weights. In each rectangle Arb evaluates a Taylor series in one coordinate at a time with the constant coefficient enclosing the whole coordinate interval and the other coordinate also enclosing its interval. The fourth coefficient therefore contains the fourth derivative divided by 24. This explains the divisor 120 in the program.

| d | I_main lower | I_base upper |
|---|---:|---:|
| 2 | 0.157733146 | 0.06253597 |
| 3 | 0.09926038871729 | 0.03945733582574 |

## Recovering the excess

For distinct bad points $p,q$ at radii $r<s$, count the ordered pair if $p$ has the least radius among **bad** points. A count of $N$ bad points yields precisely $[N-1]_+$ such pairs outside the zero-probability tie set. Earlier eligible points may occur if they have companions. The witness condition is retained throughout. See [TILTED.md](TILTED.md) for the calculation.
