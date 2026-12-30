# Lost witness area in the plane

Keep the notation of ENDPOINT.md. Write $Q=1+V_s+W_0$ and let $J(\phi)$ be the area common to the witness set $W$ and the forbidden disc of the candidate at polar angle $\phi$, divided by $\pi$. The candidate is eligible for $|\phi|\ge\alpha$, where $\alpha=\arccos U_s$. As in CUT3.md, the exact correction to the overestimate of the expected number of bad points in the presence of a witness is
$$
I_{\rm cut}=3\int_0^{1/2}\int_1^m s\,\frac1\pi
\int_\alpha^\pi\big[(Q-J(\phi))^{-5/2}-Q^{-5/2}\big]\,d\phi\,ds\,dx .
$$
Here $3=2(1+1/2)$ from one insertion after weighting by the nearest distance. The angular normalization includes reflection. The difference decreases in $Q$ and increases in $J$.

## Arc estimate

At radius $t>1$ let $D$ be the half-angle of the arc of the witness disc, and $\gamma$ the half-angle for the candidate disc. Their cosines are
$$
\frac{1+t^2-b^2}{2t},\qquad \frac{s^2+t^2-h_s^2}{2st},
$$
using clamping for empty or full arcs. Use an upper bound $\bar\alpha$ on $\alpha$. Shrink the second half-angle to at most $\bar\alpha$. The first is already at most $\bar\alpha$ since $D$ decreases in $t$, and the forbidden disc grows by containment as $s$ increases from one along its ray. At separation $\phi\ge\bar\alpha$ the arcs therefore have at least $(D+\gamma-\phi)_+$ of common length. This follows by intersecting the two intervals on the real line before wrapping onto the circle.

For a radial subinterval $[t,T]$ use the smaller $D$ at $T$ and a lower bound for $\gamma$ obtained by taking the larger cosine at the two endpoints. The latter is valid because the derivative of the cosine has the sign of $t^2-s^2+h_s^2$, hence its maximum is at an endpoint. This gives
$$
J(\bar\alpha+y)\ \ge\ J_*(y)=
\sum_{[t,T]}\frac{T^2-t^2}{2\pi}(D+\gamma-\bar\alpha-y)_+.
$$
Only $0\le y\le\pi-\bar\alpha$ is integrated. The support used is within this interval since $D\le\pi/3$ and $\bar\alpha<2\pi/3$. For the latter, $s\le13/3$, $h_s\le s$ and enlarging the outer radius by rounding costs less than $4/10^8$. The tabulated inverse cosine in TRIPLES.md also gives the bound directly.

## Directed lower sum

Use $n=480$ equal $x$ intervals and retain $s$ through the left endpoint's $m$ rounded down. The script `cut2.py` uses radial step $10/(3n)$ with nodes rounded down to the length mesh. For upper $Q,\bar\alpha$ use the upper radius and lower $x$ rounded outwards. For the two lower half-angles use the lower radius and upper $x$. These choices follow from disc containment as the radius increases along its ray, since $h_s$ grows faster than $s$. Likewise increasing $x$ shrinks both discs. The upper area bounds subtract the lower disc intersections of `best.py`. Use 120 witness shells from one to one plus the lower witness radius, with nodes rounded down. Cosines are rounded up to bound angles from below. The upper angle uses $\arccos c=\pi-\arccos(-c)$ with the sign reversed before rounding.

Sort the positive cutoffs $D+\gamma-\bar\alpha$ in descending order. Between consecutive cutoffs $J_*$ is affine with slope given by the accumulated shell weights. Starting at the largest cutoff with height zero, the code integrates on each piece using the midpoint height. For $v=J_*/Q$, use the positive Taylor terms
$$
(Q-J_*)^{-5/2}-Q^{-5/2}\ \ge\
Q^{-5/2}(40v+70v^2+105v^3)/16.
$$
The polynomial is convex for $v\ge0$. Jensen therefore gives a lower bound by evaluating it at the midpoint on each affine piece. This explains the variables `mass`, `height` and `step` in the calculation. The denominators use the upper bound on $\pi$, and the inverse power uses a floor square root at scale $10^{22}$. The radial weight is exactly the difference of the squared endpoints divided by two. With the angular weight and $dx=1/(2n)$ the overall factor is $3/(4n\pi)$ before the polynomial and fixed-point scaling.

The resulting directed lower bound is $0.0018937887830218$. The separate full-arc quadrature in `check_cut2.py` estimates approximately $0.00200494$ for the untruncated integral. The latter is a diagnostic only.
