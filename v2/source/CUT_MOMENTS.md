# A weighted angular integral for the planar cut correction

This gives the planar overlap correction. It retains the prices and layer identity of ENDPOINT.md. Run `python3 -B cut_moments.py 85 50 240 240 160 8` with Python and python-flint 0.9.0. The arguments are the percentages for $a,B=2c-1$, three grid counts and the Taylor degree. At $(a,c)=(17/20,3/4)$ the result is

$$I_{\rm cut}>0.002004742019671076.$$

## Arc lengths

Use $0\le x\le B<a<1$, $0\le r\le1$ and put
$$
\ell=x/(1-a),\quad b=1-x/a,\quad s=1+\ell r,\quad
h=b+(s-1)/a,\quad v=s^2-h^2,\quad Q=1+W_0+V_s.
$$
Here $W_0,V_s$ are areas in units of $\pi$ as in ENDPOINT.md. With $0\le z\le1$, write $t=1+bz$ and define
$$
\cos D=\frac{1+t^2-b^2}{2t},\qquad
\cos\gamma=\frac{t^2+v}{2st},\qquad
\cos\alpha=\frac{1+v}{2s}.
$$
Each cosine lies in $[0,1]$. In particular $s-h=x(1-r)/a<1$, $s+h\ge1+b$ and $0<h\le s$. The witness arc at radius $t$ has half-width $D$, which decreases with $t$. The forbidden disc at $s$ contains the forbidden disc at radius one on the same ray since its radius grows faster than $s$. Thus $D\le D(1)\le\alpha$. The eligible directions have angular separation $\phi=\alpha+y$ with $y\ge0$. Intersection of the arcs on the real line gives a common length at least
$$
[\min(2D,D+\gamma-\alpha-y)]_+ .
$$
For $y>\pi-\alpha$ this expression vanishes as $D+\gamma\le\pi/3+\pi/2$. In particular we may extend this lower integral to $y\ge0$.

On each cell in $x,r,z$ use an upper bound $e\ge[\gamma-\alpha-D]_+$. The common length is then at least $[D+\gamma-\alpha-e-y]_+$. One explicit choice follows from
$$
\gamma-\alpha\le\frac{[\sqrt v-1]_+^2}{2s\sin\alpha},\qquad
v\le(1-a+x)^2/(1-a^2).
$$
Indeed, the minimum of the cosine of $\gamma$ on $t\ge1$ occurs at $\max(1,\sqrt v)$. The tangent bound for the concave inverse cosine at $\cos\alpha$ proves the first inequality. Maximizing the quadratic $s^2-h^2$ proves the second. Use the largest $x$, the smallest $s,\alpha$ and the smallest $D$ available in the cell, subtracting this last angle before taking positive part.

## Convexity with two weights

Let $J(y)$ denote the common area of the two discs outside the unit disc, in units of $\pi$, set to zero beyond the eligible interval. The claimed replacement estimates
$$
I_{\rm cut}=\frac3\pi\int \ell s Q^{-5/2}
\int_0^\infty \left[(1-J(y)/Q)^{-5/2}-1\right]\,dy\,dx\,dr.
$$
Use averages over a rectangle $R$ in $x,r$. Write $H=\langle \ell sQ^{-5/2}\rangle_R$. For each interval $U_j$ in $z$ take the weighted mass and mean
$$
M_j=\left\langle \int_{U_j}\ell s b t Q^{-7/2}\,dz\right\rangle_R,\qquad
d_j=\operatorname{mean}_j(D+\gamma-\alpha-e),
$$
where the mean uses precisely the density of $M_j$. Since $t\,dt=bt\,dz$, Jensen's inequality for positive part gives
$$
\langle \ell s Q^{-7/2}J(y)\rangle_R
\ge \frac1\pi\sum_j M_j[d_j-y]_+ .
$$
Apply Jensen again to each positive Taylor term of $(1-u)^{-5/2}-1$, now under the weight defining $H$. A lower bound on the contribution of the rectangle is
$$
\frac{3|R|}\pi\sum_{k=1}^K
\frac{(5/2)_k}{k!\,\pi^k H^{k-1}}
\int_0^\infty\left(\sum_j M_j[d_j-y]_+\right)^kdy ,
$$
with rising factorial $(5/2)_k$. Upper bounds on $H$ and lower bounds on the retained $M_j,d_j$ suffice.

## Computing angular means

Write $f=\ell Q^{-7/2}$ and use the eight smooth rectangle averages
$$
H,\qquad Z_i=\langle f s b^{i+1}\rangle_R\ (i=0,1,2),\qquad
L=\langle f b(1+v)/2\rangle_R,\qquad
G_i=\langle f b^{i+1}\rangle_R\ (i=1,2),\qquad
L_1=\langle f b^2(1+v)/2\rangle_R.
$$
For $u,q$ the ordinary averages of $z,z^2$ on $U_j$, put $m=Z_0+uZ_1$. Then $M_j=|U_j|m$. The three weighted cosine means are
$$
\bar c_D=1+\frac{Z_2(q-1)}{2m},\quad
\bar c_\gamma=\frac{L+uG_1+qG_2/2}{m},\quad
\bar c_\alpha=\frac{L+uL_1}{m}.
$$
The identities follow by multiplying the cosines by $sbt$. Inverse cosine is concave on $[0,1]$. Hence $\arccos\bar c_\alpha$ is an upper bound on the mean of $\alpha$. For $D,\gamma$ use the affine chord of inverse cosine on an interval enclosing the corresponding cosine throughout the cell. Applying it at the weighted cosine mean gives a lower bound on the mean angle.

At fixed $z$, increasing $b$ increases either arc width because the tested radius moves at speed $z\le1$ while the disc radius grows at speed one. Increasing $s$ also increases $\gamma$ by inclusion. Use the independent endpoints of $s,b$ that minimize or maximize the widths, clamping enclosure limits to $[0,1]$ for the actual cosines. At fixed $s,b$ the maximum cosine of $\gamma$ in $t$ is at an endpoint, and the minimum uses $\sqrt{\max(0,s^2-h^2)}$ clamped to the $t$ interval. The cosine of $D$ increases with $t$. These choices also give a lower bound on $\alpha$ at the lower endpoints of $s,b$ and $t=1$.

## Directed arithmetic

The grids are uniform in $x$, use knots $j(p+j)/(2p^2)$ in $r$, and $1-(1-j/m)^2$ in $z$ with respective counts $n,p,m$. The averaging rule for the eight moments on each rectangle is tensor Simpson with the directional fourth-derivative enclosures of ENDPOINT.md. For either coordinate the error in the average is bounded by the supremum of the absolute fourth series coefficient times the fourth power of the width divided by 120. The script uses 96-bit Arb arithmetic, evaluates those coefficients over the full rectangle and adds the error radii. A rectangle with unresolved derivatives or nonpositive lower bound on $H$ may be discarded, and unresolved positive angular terms may be omitted. No rectangles were discarded in the displayed run.

Positive cutoffs and masses are rounded down to multiples of $10^{-18}$. Sort the cutoffs in descending order. On a consecutive interval of width $w$ the sum of ramps is affine with endpoint values $A,B$. Its $k$th power integrates exactly to
$$
\frac{w}{k+1}\sum_{j=0}^k A^jB^{k-j}.
$$
The integer recurrence in the script uses widths scaled by $10^{18}$ and heights scaled by $10^{36}$, and the final Arb sum restores the factors and uses the upper endpoint of $H$. This is a lower bound on the one correction. It does not change the first-moment base term or the repeated-failure estimate.
