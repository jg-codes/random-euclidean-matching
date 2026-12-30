# The mean angle of an auxiliary witness

This last refinement is used in **both** repeated-failure calculations. In ENDPOINT.md replace $b/9$ in the two spatial angular penalties by $D_*$. In PLANAR.md replace $b/12$ in the planar penalty by $D_*$. No two estimates of the repeat term are added.

The auxiliary point is uniform in $W=B(e,b)\cap\{|z|>1\}$. Let $\delta$ be its unsigned angle from $e$. We need an upper bound $D_*$ on $\mathbb E[\delta]/(2\pi)$. The preceding proofs give the correct monotonicity via convexity of the angular bounds. Write
$$
D(t)=\arccos((1+t^2-b^2)/(2t)),\qquad 1\le t\le 1+b.
$$
This decreases with $t$. For each layer cell use the larger witness radius $b$ at its left endpoint in the numerator and the smaller normalized volume $W_0$ at the right endpoint in the denominator. This is safe because the unnormalized integral of the nonnegative angle increases by set inclusion. It requires no monotonicity of the mean.

In the plane the angular integral of the unsigned angle from $-D$ to $D$ equals $D^2$. In space the integral from zero to $D$ of $\delta\sin\delta$ is $\sin D-D\cos D$. The latter also has an azimuthal factor $2\pi$. Both expressions increase with $D$. Divide each result by unit ball volume. With 256 equal intervals $[t,T]$ covering $[1,1+b]$, `radius.py` therefore uses
$$
D_*=\frac{1}{2\pi W_0}\sum_{[t,T]}
\begin{cases}
(T^2-t^2)D(t)^2/(2\pi), & d=2,\\
(T^3-t^3)(\sin D(t)-D(t)\cos D(t))/2,&d=3 .
\end{cases}
$$
This gives $I_{\rm repeat}>0.007319449672898948$ in the plane and $I_{\rm repeat}>0.002923575415540485$ in space with the packing refinements. These are the only repeat terms used. The directed implementations are `planar.py` and `sphere.py`. The independently written floating-point matrix check in `check.py` gives 0.007319449672898947 and 0.002923575415540484. The small differences are consistent with double precision and have no bearing on the directed conclusions.
