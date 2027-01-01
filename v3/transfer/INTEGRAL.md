# A four-variable positive integral

This is the numerical supplement to [the finite payment](SHIFT.md). It uses the same radial coordinates as [the previous contact calculation](../CONTACTS.md) and its ball-extension calculation. The two new sets of layers have a separate positive integral.

## 1. Measure

Use unit-intensity Poisson input and divide scaled volumes by $v$, the volume of a unit ball in dimension $d$. For the Palm point $x$, insert $y,z$ at physical distances $\rho L,L$ and require $|yz|>L$. The angular mass is
$$
 w_2(\rho)=1/2+\arcsin(\rho/2)/\pi,\qquad
 w_3(\rho)=1/2+\rho/4 .
$$
This follows by the cosine rule at $x$. Charge the triple only at its distinguished endpoint $x$. The two physical radial factors multiply to $\mu\,d\mu\,d(\rho^d)$ for $\mu=v L^d$. For fixed $L,\rho$, changing the physical height $h$ to $u=L/(2h)$ gives $|dh/du|=L/(2u^2)$. Here $L$ is the physical middle length. The angular note uses $L$ locally for the scaled distance from $z$ to $w$. In the scaled units insert $q$ from $z$ and $w$ from $q$ at distances $R,S$ as in the main note. Their radial factors are $\lambda^2 d(R^d)d(S^d)$, $\lambda=\mu/u^d$. Each inserted role is unique. These are ordinary ordered Poisson insertion formulas, obtained on a bounded window by conditioning on the point count and summing over ordered distinct labels.

Let $G$ denote a lower mass of angular choices including $w_d(\rho)$, and $V$ an upper bound on the normalized volume of the five void balls. The residual void probability is at least $e^{-\lambda V}$. With $\nu=4+1/d$ the $\lambda$ integral is $\Gamma(\nu)V^{-\nu}$. Consequently each branch's gain in expected length per point is at least
$$
 \frac{\Gamma(\nu)}{4d v^{1/d}}
 \int G V^{-\nu}\ d(\rho^d)\ d(u^{2d})\ d(R^d)\ d(S^d).            \tag{1}
$$
The domain imposes the tests of [§2](SHIFT.md). Equivalently, the remaining angular tests enter through $G$. We may discard any nonnegative part. For bounded scaled parameters and bounded intensity range bounded away from zero, all required voids and inserted sites fit in a bounded window. The standard fixed-volume Palm limit of the previous payment therefore applies on each such truncation. Exhaust the positive integral by monotone convergence. Equivalently use finite truncations of the extra layers together with all the old lower payments, then pass to the limit. No independence between different credited events is required.

## 2. Upper bounds on void volumes

For two balls of radii $Z\ge X$ at distance $t$, bound the normalized volume of the smaller ball outside the larger by $E(Z,X,t)$. Take zero for $t\le h=Z-X$ and $X^d$ for $t\ge Z+X$. In between use
$$
 E=j_d X^{d-1}(t-h)
 \left(1-\frac{d-1}{2}\frac{(t-h)^2+3h(Z+X-t)^2/t}{12X^2}\right),
 \quad j_2=100/157,\quad j_3=3/4 .
$$
The derivative of the actual extension with respect to separation $b$ equals
$$
       \frac{v_{d-1}}{v_d}X^{d-1}
       \left(1-\left(\frac{b^2+X^2-Z^2}{2Xb}\right)^2\right)^{(d-1)/2}.
$$
Indeed, a line parallel to the motion contributes derivative one just where its intervals partially overlap. These lines fill the transverse disk cut out by the common boundary. Integrate the upper tangent $1-(d-1)s/2$ at zero for $(1-s)^{(d-1)/2}$. The average of the squared fraction on $[h,t]$ is exactly the rational expression above by integration. This is the extension estimate in [the earlier contact calculation](../CONTACTS.md), written as a sum of squares. Also $2/\pi<100/157$. When the separation is known only from above, apply monotonicity of the **actual** extension first, then its upper estimate.

If $X>Z$, use $E(Z,X,t)=X^d-Z^d+E(X,Z,t)$ by subtraction of the common intersection. Round the volume difference and the smaller-ball contribution upward separately.

Enlarge the five void radii to boxwise upper bounds $Z,X,X,Q,T$ about $z,x,y,q,w$. Upper-bound their union by starting from the ball at $z$ and adding new volume beyond any single earlier ball. With upper separations this gives
$$
 \begin{aligned}
 V={}&Z^d+E(Z,X,u)+\min\{E(X,X,\rho u),E(Z,X,(1+\rho)u)\}\\
     &+E(Z,Q,R)+\min\{E(Q,T,S),E(Z,T,R+S)\}.
 \end{aligned}
$$
In this formula $Z$ is a radius bound. Round each volume term up at scale 1,024.

## 3. Four radial bins

The program [layers.cpp](layers.cpp) uses $n=198$. This places $1/(2c)$ on a bin boundary in both dimensions. The $\rho,u$ bins have width $1/n$ on $[0,1]$. Omit the first $u$ bin. The $R,S$ bins have width $1/(2n)$ on $[0,2]$. Omit the first $S$ bin. Retain a whole box only when the radial requirements of [the finite proof](SHIFT.md) hold using adverse endpoints, ignoring null faces. Angular tests are accounted for separately. No boundary boxes need a continuity correction because the integral is positive.

Let $p,P$ denote lower and upper $\rho$, $u,U$ the bounds on $u$. Use a length scale $H=4n^2$ so that $\rho u$ at corners is exact. Round upper radii upward. The largest $B$ occurs at $u$ and the smallest at $U$. For the radius $A$, bound the two expressions for the doubled demand and affine intercept from above by
$$
      \max(PU,1-2(1-P)u),\qquad
      \max((1-a)PU,\,1-2u+(2-a)Pu)
$$
respectively. Both choices in each maximum are monotone in the required directions. Round both terms up on division. Clip the upper bound for $A$ by the enlarged $B$ since $A\le B$. Denote the other endpoints by $R_-,R_+$ and $S_-,S_+$.

* For the outer case check $R_-\ge 1$, $R_+ \le B(U)$ and $S_- \ge\max((R_+-1/2)/c,(R_+-1)/a+U)$. Check $U\min(2c,1+a-ap)\le1$. Use $Q=S_+$ and $T=2(S_+-R_-+1/2)$. Here $M_+=\max(1,(1+S_+)/2)$. Take $J_+$ to be the maximum of $U,S_+,R_+-(1-P)u$ and, in the plane only, $2R_+-1-a S_-+aPU$. The additional term is rounded up, using $S_-\ge PU$.
* For the inner case check $1\ge R_+\ge R_-\ge\max(1/2,U)$ and $\min(2cU,(2-p)U,2R_+-S_-)\le1$. Whenever $R_-<(2-p)U$ include the possible increase at $X$ using the upper doubled demand. For $R_-\ge1/(2c)$ take $K_\pm=R_\pm$. Otherwise take $K_\pm=1$ and require $S_-\ge1-R_-$. On the smaller diagnostic grids use this stronger condition throughout any bin straddling $1/(2c)$. The proof for $K=1$ uses only its stronger separations and remains valid above the cutoff. Use $Q=R_+$ and start $T$ at $K_+$. When $S_+>2R_--1$ take the maximum with $(S_+-R_-+1/2)/(1-c)$. Use $M_+=\max(K_+,(1+S_+)/2)$. For $J_+$ take the maximum of $U,S_+$ and
$$
 \min\left(R_+,(1+S_+)/2,1/2+S_+-(1-c)K_-\right)-(1-P)u .
$$
This uses the three terms of $E$ in the five-site calculation. These rules round upper bounds up on the length lattice. The guard $S_+\le R_-$ always applies.

## 4. A direction table for each pair of radial bins

Here are details for checking [the intermediate direction](TURN.md) against [turn.hpp](turn.hpp). Let $N=1024$, $C=2^{24}$. The driver [layers.py](layers.py) uses 160-bit Arb intervals to certify each $c_i=\lfloor C\cos(i\pi/N)\rfloor$ with exact axis values. The code checks that they decrease strictly. For the bin $[(i-1)\pi/N,i\pi/N]$ of the successive-step angle, use weight $1/N$ in the plane. In space the cosine is uniform, so use $\lfloor(c_{i-1}-c_i-1)/2\rfloor/C$.

Writing $t=c_i/C$, a lower bound for $|zw|^2$ is the maximum of
$$
 (R_--S_+)^2+2R_-S_-(1+t),\qquad
 R_-^2+S_-^2+2R_-\min(t S_-,t S_+).
$$
For the latter first decrease $R$ to $R_-$, which is safe since $R_-\ge S_+$. Round the square root down on the length lattice to $l$. Keep the bin only for $l\ge\max(R_+,M_+)$. Then the cosine of the turn between the two rays is at least
$$
                \frac{R_-^2+l^2-S_+^2}{2R_+l} .
$$
Indeed it increases with $|zw|$ on $[R,\infty)$. Use the cosine table to round the turn up in units of $\pi/N$, using $c_k+1$ to bound a grid cosine above, or the exact right angle. In the same units round $\arccos(M_+/l)$ down using $c_k$.

To compute the first clearance let $b=\max(0,R_-^2-J_+^2)$. Why can we use zero if $J_+>R_-$? The required distance is $J$ at the actual configuration. In the outer layer $a(S-u)\ge R-1$ gives $2R-1-a S+a\rho u\le R$. In the inner layer $E\ge S-R+1/2$ gives $1/2+S-E-(1-\rho)u\le R$. Every other term in $J$ is at most $R$ too. Thus $R^2-J^2\ge b$ pointwise even when the box endpoints are in the opposite order. We never require clearance to the larger distance $J_+$.

A lower bound for the argument of arcsine before clipping is the minimum of $(s+b/s)/(2R_+)$ on $[u,(1+P)U]$. Clamp $\sqrt b$ to this interval. If it is internal, the value is $\sqrt b/R_+$. Integer square roots use verified adjacent integers after a floating proposal. Round the argument down at scale $2^{13}$ and clip at one. Use the sine table obtained by reversing the first quadrant of the cosine table, rounding the angle down. A threshold greater than one means that particular test is automatic.

Tabulate the lower bound in [equation (1) of the angular note](TURN.md) at the 17 knots $X=k/32$. Round the minimum $g$ down at scale $N$, including for negative values. Evaluate $F_d(g)$ from the same table or the linear lower estimate and round down at scale $C$. Sum over retained bins, interpolate down and deduct their accumulated lower mass times the mean angle bound $D_d(P)$ rounded up at scale $C$. Take the positive part and floor at scale $2^{17}$. Multiply by the lower bound $1/2+7p/44$ or $1/2+p/4$ on $w_d(\rho)$, also rounded down at this scale. The planar bound uses $\arcsin t\ge t$ and $\pi<22/7$. Floor this product at the same scale.

## 5. Final integers

The two products of radial differences in (1), one for $\rho,u$ and the other for $R,S$, are separately floored at scale $2^{36}$. The table indexed by the rounded volume $m/1024$ stores the integer
$$
          \left\lfloor 2^{28}(1024/m)^{4+1/d}\right\rfloor .
$$
This is verified by raising both bounding integers to power $d$ and clearing denominators. Multiply the four integer factors and sum, then divide by $2^{117}$. Use the coefficient $105/128$ in dimension two. In dimension three use $478731104759/10^{12}$, checked below the gamma expression by Arb in [layers.py](layers.py). The reported combined floor uses the sum of the two integer numerators before rounding. All nominal scales are powers of two except the volume and length conventions explicitly given above.

The lattice at $n=198$ has $H=156816$. In the angle routine the largest cosine comparisons are bounded by $20 H^2(C+1)<2^{63}-1$. The product under the integer square root for the first clearance is at most $4H^2\,2^{26}$. The volume numerators and products of weights use signed 128-bit arithmetic. The accumulated integer is below $2^{124}$ because the two radial products telescope to at most $2^{2d}$ before restrictions and the remaining normalized factors are at most one. The full program also runs with assertions and undefined behaviour checks.

| Dimension | Outer | Inner | Combined increment, rounded down |
|:--|--:|--:|--:|
| [Plane](planar.txt) | 0.00003853742241863 | 0.00002326598411542 | 0.00006180340653405 |
| [Space](spatial.txt) | 0.00003699488387823 | 0.00002613351792207 | 0.00006312840180031 |

Each column is rounded after its own sum. The two displayed increments in space therefore add to one unit less than the displayed combined increment.

## 6. Reproduction

From the repository root use the dependencies in [Evidence](../EVIDENCE.md) and run

~~~sh
python3 -IB v3/transfer/check.py --small --ubsan
python3 -IB v3/transfer/check.py --full --ubsan
~~~

Both modes check the finite examples. [An independent implementation](audit.py) uses rational arithmetic, the cosine half-angle identity and integer bisection on a ten-bin grid. It also checks the large-grid arithmetic using a Taylor minorant for the exponential in the gamma integral and Machin's identity for $\pi$. The full mode recomputes both 198-bin sums with the main implementation. Only the smaller grid has a second implementation.
