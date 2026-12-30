# Witness volume lost to a second ball

This is a replacement **whole triple contribution** for the symmetric sweep in TRIANGLE.md. Keep its capped vertex, active triple and pair rules, parameters, compact truncation, ordered sweep event and gamma average in TRIANGLE.md. Here the geometric event has not changed. The new estimate measures loss of companion volume averaged over the moving boundary. It can coexist with lower bounds from events disjoint from the original sweep at each layer. Do not count a second estimate of the same sweep.

## One moving ball and one blocker

Fix a level $k$ and a growing ball with radius $P$ centered at the origin. A second ball has radius $R$ and center $Le$ with $|e|=1$. At an active point $p=Pv$, necessarily $k\le P$. Write $\kappa=k/P$. We need an upper bound on the loss from this second ball, averaged over the **entire** sphere of $v$, taking zero if $p$ lies inside the blocker. We ignore other exposure restrictions in this upper bound. Loss is volume of the portion of $B(p,k)$ outside the growing ball but in the blocker, divided by $v_d k^d$ where $v_d$ is unit ball volume. Summing this bound separately for each other ball is valid by subadditivity.

Write $q=tw$ for the candidate companion, $t=P+kz$, $0<z<1$. Set
$$
 A=\frac{P^2+L^2-R^2}{2PL},\qquad C=\frac{t^2+L^2-R^2}{2tL},\qquad
 \tau=\frac{P^2+R^2-L^2}{2PL},\qquad \nu=\frac{k}{2L}.
$$
The angular tests are $v\cdot e\le A$, $w\cdot e\ge C$ and $|w-v|\le r$. Elementary subtraction gives
$$
 r=\kappa\sqrt{\frac{1-z^2}{1+\kappa z}},\qquad
 C-A=\frac{\kappa z(\tau+\nu z)}{1+\kappa z}.
$$
The relative angle $\phi$ of $v,w$ ranges up to $\gamma=2\arcsin(r/2)$ and $r\le1$. For fixed relative angle we can take $v,w$ fixed and $e$ uniform. If $C<A$, first use $C=A$, then add the full measure of the band swept out by the change from $A$ to $C$. Thus, except for this band, take $\delta=(C-A)_+$ and use threshold $A+\delta$ at $w$. When $A\notin(-1,1)$, or $A+\delta\ge1$, the angular part has zero measure. Set $s=\sqrt{1-\mathrm{clamp}(A,0,1)^2}$.

## Space

Let $B(\phi)$ be the resulting fraction with $v\cdot e\le A$ and $w\cdot e\ge A+\delta$. It vanishes at zero. In the partial overlap regime rotate the second cap by its angle $\phi$. The derivative of the area of that cap outside the first one, as a fraction of the sphere, is
$$
 B'(\phi)=\frac1{2\pi}\sqrt{1-\frac{\delta^2}{4\sin^2(\phi/2)}
                  -\frac{(2A+\delta)^2}{4\cos^2(\phi/2)}}.
$$
Indeed, the normalized intersection derivative with respect to the cosine $u$ of separation is $\sqrt{(1-A^2)(1-(A+\delta)^2)-(u-A(A+\delta))^2}/(2\pi(1-u^2))$, by integrating the normal velocity along the moving cap boundary as in TRIANGLE.md. Multiply by $\sin\phi$ and simplify. Outside the partial regime the derivative is zero. Integrate along the continuous piecewise smooth function.

For $y=2\sin(\phi/2)\le r$, the derivative is bounded by $\sqrt{[s^2-\delta^2/y^2]_+}/(2\pi)$ because the last square in the original radical costs at least $[A]_+^2$ for the nontrivial case. Use $d\phi=dy/\sqrt{1-y^2/4}\le dy/\sqrt{1-r^2/4}$. At a given chord $b\le r$, integrating gives the upper bound
$$
 \frac{s}{2\pi\sqrt{1-r^2/4}}
 \left(\sqrt{b^2-(\delta/s)^2}-\frac{\delta}{s}\arccos\frac{\delta}{sb}\right)
$$
when $b>\delta/s$ and zero otherwise. The mean over the allowed $w$ has chord density $2b/r^2$. Integrating the last display yields at most
$$
 \frac{sr}{2\pi\sqrt{1-r^2/4}}h(x),\qquad
 x=\min(1,\delta/(sr)),\qquad
 h(x)=\tfrac13(2+x^2)\sqrt{1-x^2}-x\arccos x.
$$
If $s=0$ the angular term vanishes. We use $h(x)\le g(x)=\frac23(1-x)^2(1-x/3)$. For a proof, $h'=x\sqrt{1-x^2}-\arccos x$ and $h''=2\sqrt{1-x^2}$. The difference $g-h$ vanishes at both endpoints, has derivative $\pi/2-14/9>0$ at zero and derivative zero at one, and has strictly positive second derivative near one. Its second derivative $20/9-4x/3-2\sqrt{1-x^2}$ has at most two zeros, as seen by squaring. A negative value inside would force at least three interior zeros of the second derivative by Rolle's theorem.

The cap for $w$ has fraction $r^2/4$ of the sphere. Multiply by $3(t/k)^2r^2/4$ for the radial and cap measures. Using $\kappa\le1$ gives $1-r^2/4\ge(3+z)/4$ and
$$
 x\ge x_0=\min\left(1,\frac{z(\mu+\eta z)}{\sqrt{(1-z^2)(1+z)}}\right)
$$
where $0\le\mu\le\tau/s$ and $0\le\eta\le\nu/s$ when $\tau\ge0$, and $\mu=\eta=0$ otherwise. Using that $g$ decreases gives the upper loss
$$
 \frac{\kappa s}{4\pi}\int_0^1
 \sqrt{\frac{4(1+z)}{3+z}}(1-z^2)^{3/2}(1-x_0)^2(1-x_0/3)\,dz
 + \frac{3\kappa}{8}\int_0^1 z(1-z^2)[-\tau-\nu z]_+\,dz. \tag{1}
$$
The second term is the band contribution since its fraction at a given angle is at most $(A-C)_+/2$, including when a threshold is out of range.

## Plane

Set $\alpha=\arccos A$, $\beta=\arccos(A+\delta)$ for nontrivial angular terms. The fraction in the smaller arc outside the larger one is bounded by $[\phi-(\alpha-\beta)]_+/(2\pi)$. Translate along their common great circle. No loss is incurred before the smaller arc first leaves the larger one, and a further shift can add at most the length of the shift. Since $\alpha-\beta\ge\delta/s$ by integration of the inverse cosine derivative, integrate $[\phi-\delta/s]_+/(2\pi)$ from zero to $\gamma$. The radial and angular outer factor is $2t/(\pi k)$, including the two signs of the direction angle. By $\gamma\le\pi r/3$, the angular contribution is at most
$$
 \frac{\kappa}{18}\int_0^1(1-z^2)
 \left[1-\frac{3z(\mu+\eta z)}{\pi\sqrt{(1-z^2)(1+z)}}\right]_+^2\,dz . \tag{2}
$$

For the additional band when $C<A$, both thresholds are positive because $P^2+R^2<L^2$ then. Put $G=\arccos(\mathrm{clamp}(C,-1,1))-\arccos(\mathrm{clamp}(A,-1,1))$. Its measure fraction is $G/\pi$. Always $G\le (\pi/\sqrt{2})\sqrt{A-C}$ by maximizing the angle difference at the right endpoint and using $\arcsin x\le\pi x/2$. Also $G\le(A-C)/s$ for $A<1$. The upper bound on the band contribution is the integral of $2t\gamma G/(\pi^2 k)$. With $a_*=[-\tau]_+$, $z_*=\min(1,a_*/\nu)$, set
$$
 I=\int_0^{z_*}z(1-z^2)(a_*-\nu z)\,dz.
$$
This is also the integral in the second term of (1). For the plane the first bound on $G$, together with $\gamma\le\pi r/3$, gives at most $\sqrt{2\kappa z_* I}/3$ by Cauchy–Schwarz. The second bound, when available, gives at most
$$
 \frac{2\kappa}{3\pi s}\int_0^{z_*} z(1-z^2/2-z^4/8)(a_*-\nu z)\,dz.
$$
Here $\sqrt{1-z^2}\le1-z^2/2-z^4/8$ and $1/\sqrt{1+\kappa z}\le1$. The code takes the smaller applicable upper bound and adds it to (2).

## Rounding the losses

Use lower endpoints of $\tau,\nu$ throughout. This enlarges the band, decreases the angular thresholds, and is conservative even if a cell crosses $\tau=0$. Use the upper endpoint of $\kappa$, the upper endpoint of $s$ for the angular part and the lower endpoint of $s$ in the second planar band estimate, only if that lower endpoint is positive and the true growing cases have $A<1$. For the latter, the code checks the angular cosine interval directly. The table rounds $\mu,\eta$ down in steps of $1/32,1/16$, respectively, capped at 8 and 3. Its 96 radial intervals each use the right endpoint for the increasing square root in (1), the left endpoint for decreasing $1-z^2$ and the left endpoint for $x_0$ or the corresponding argument in (2). The map $z/\sqrt{(1-z^2)(1+z)}$ is increasing. The band integrals use their polynomial primitives.

## From the loss to the layer bound

Use the mean effective volume of TRIANGLE.md, with $f(w)=(h/(h+w))^3$ for the gamma rate $h>0$. For each level slab $[k,K]$ let $H_i$ be upper bounds for the mean normalized volume of the swept union at its knots. Write $k'$ for the true active level. The single-ball fraction of companion volume outside the active ball is at least
$$
 D=1/2+\begin{cases}
 k/(3\pi Z_+(k)) & d=2,\\
 3k/(16Z_+(k)) & d=3.
 \end{cases}
$$
This uses the largest radius $Z$ and monotonicity of $k'/Z(k')$. Use the rotation bound in (2) of TRIANGLE.md to put $p_*=1/2-\alpha$, an upper bound on the penalty in that argument, using its same conservative $\chi,\zeta$ and angular separation bounds on this slab. For an exposed point let $L$ be the true lost fraction due to the other two balls. The available volume is at least
$$
 (k')^d\{D-\min(L,p_*)\}.
$$
This takes the better of two valid bounds. In particular it need not assert that the actual loss is at most $p_*$. Write $w\le k^dD$ for a rounded lower endpoint and $w_-\le w-k^dp_*$ for a further positive rounded lower endpoint. Convexity on the segment from $w$ to $w_-$ gives
$$
 f(|W|)\le f(w)+\frac{f(w_-)-f(w)}{p_*}L. \tag{3}
$$
Indeed, the interpolated volume between these endpoints at weight $\min(L,p_*)/p_*$ is a lower bound before applying decreasing $f$. Replacing the weight by $L/p_*$ on the right can only increase the upper estimate.

To integrate the $L$ term, each moving ball of radius $P(k')$ gives exposed locations in the volume differential $d(P(k')^d)$ times its exposed fraction of directions. The active labels are disjoint up to null sets. Integrate the loss against the **entire** sphere, including zero on the interior of the blocker, as in (1) or (2) plus its band. For each of the six ordered pairs multiply this upper loss by the full volume increase bound for the first ball. The $xy,yx$ terms are equal. For $xz,zx$ use distance one. For $yz,zy$ take equal probability bins in the actual conditional orientation distribution. In space the squared length is uniform from $1$ to $(1+\rho)^2$. In the plane the angle $\lambda$ opposite the anchor orientation, with $|yz|^2=1+\rho^2+2\rho\cos\lambda$, is uniform from $0$ to $\arccos(-\rho/2)$. Enclose the distance on each bin and average the resulting upper bounds.

For an active radius with parameters $m_i,b_i,h_i$ as in TRIANGLE.md, the growing part starts no earlier than
$$
 s_i=\max\left(\frac{\max(m_i,1-m_i)}{c},\ h_i,\ \frac{1-b_i}{a}\right)
$$
by inversion of the clamped affines. It stops at $B_i$. Let $l=\max(k,s_{i,-})$, $u=\min(K,B_{i,+})$. If $u\le l$ there is no mass. Otherwise take $Q=P_+(u)$ and $\Delta=a(u-l)$, using $c$ instead of $a$ if $b_i+al\ge m_i+cl$ throughout the cell. The upper volume increment is $Q^d-[Q-\Delta]_+^d$. Also $\kappa\le\min(1,u/P_-(u))$. The loss function takes the entire interval $[P_-(k),P_+(K)]$ of radii and the corresponding blocker interval. The sweep may start at the larger of the original starting level and a common lower bound on $s_i$, ignoring an identically constant ball in the latter minimum.

## Optional radial reduction

For normalized position $x=(k'-k)/(K-k)$, the right side of (3) can be decreased by $b x$, with
$$
 b=f(w)\frac{3d(K-k)w_-}{k\{h+w_-+3((K/k)^d-1)w_-\}}.
$$
To verify this let $V$ be the interpolated volume used in (3). We have $w_-\le V\le w$ and $|W|\ge V(k'/k)^d$. Thus $f(|W|)/f(V)\le (1+y)^{-3}$ with $y=((k'/k)^d-1)w_-/(h+w_-)$. The decrease from one is at least $3y/(1+3y)$. Lower-bound the numerator using convexity of the power at $k$ and bound the denominator at $K$. Finally $f(V)\ge f(w)$, proving the reduction.

For any $u\in[0,1]$ use $f(w)-bu$ as the constant base factor throughout the slab and pay an extra $b[u-x]_+$. For a ball with maximal radius $P_+(K)$ the exposed volume per unit $x$ is at most $M=d a (K-k)P_+(K)^{d-1}$, vanishing before $s=[s_{i,-}-k]_+/(K-k)$. For the two equal balls one can multiply this upper density by the fraction outside the other ball. Use the cosine $\rho_1/(2X_-(k))$ for the upper remaining fraction $(1+\cos\theta)/2$ in space or $1-\theta/\pi$ in the plane. This gives an upper additional cost $bM[u-s]_+^2/2$ per ball. A heuristic chooses $u$ from the volume difference and the two density bounds. Any choice in $[0,1]$ is valid.

The slab's constant base factors are replaced by suffix maxima and multiplied by successive differences of $H_i$. The sum includes $H_0$ with coefficient one before collecting terms. Collecting gives all nonnegative coefficients, so replacing true mean volumes with upper bounds is valid. Add the separate loss and radial costs. Also compute a version without the radial reduction and a rotation-only version using $f(w_-)$ alone. For each rectangle take the least upper volume of the applicable methods. These three ablations share one rate, one angular union calculation and one grid. The rotation-only ablation omits the former exposed-sector corrections. The previous full triple bound on its own grid is the relevant comparison for a new numerical claim.

## Computation and checks

The old and new total triple terms, in absolute cost per point, are as follows. The middle two columns are ablations on the new common grid.

| Dimension | Earlier full term | Rotation only | With mean loss | With radial reduction | Gain over earlier full term |
|---|---:|---:|---:|---:|---:|
| 2 | 0.00405351319507316 | 0.00339113810179014 | 0.00412846240163844 | 0.00419805859837651 | 0.00014454540330335 |
| 3 | 0.00307796637258508 | 0.00274615302362235 | 0.00317067114713154 | 0.00320580205232090 | 0.00012783567973582 |

The gains are 3.566% and 4.153% of the earlier triple terms, respectively. They are not percentages of the matching constants. On the 552-cell smoke grids the new floors are only 0.00314758380955026 and 0.00252238398167037. The same formulas lose to the previous full results at such low resolution. The small grids test reproducibility without supporting the stronger claim.

The source is bound.cpp compiled with C++20 and assertions, with directed.hpp adapted from the 44-bit dyadic interval arithmetic in integer.hpp. The orientation mean, spherical overlap kernel and compact truncation are the ones in TRIANGLE.md. The new estimate no longer relies on its exposed-sector subtraction. Files layer2.json and layer3.json record the directed evaluations. Only the integer field floor divided by denominator is the chosen lower term.

The full parameters $n=48,m=36,q=3,b=8$ produce 21,879 nonempty rectangles per dimension, each with $m$ level slabs, $q$ volume shells and $b$ orientation bins. The $\rho$ knots use $u(7-3u)/4$ for $u=i/(3n)$, omitting the first interval at zero. The layer knots are uniform on each of $[0,0.1],[0.1,0.3],[0.3,0.75],[0.75,1.5],[1.5,3]$ with $n,n,\lfloor 2n/3\rfloor,\lfloor n/3\rfloor,\lfloor n/5\rfloor$ cells. Layers beyond 3 are dropped. Use the actual downward-rounded knots as the partition. All discarded integrands are nonnegative.

For the conditional mean volume at each knot enlarge the two radii to their upper endpoints. Use the two-ball intersection volumes for $xy,xz$. Subtract the omitted $yz$ overlap outside $x$ using the common shell mean and angular probability of TRIANGLE.md. In 3D, if a denominator is too small to resolve, use only its nonnegative base term. In 2D use the circular segment formula in TRIPLES.md. Applying suffix minima to these upper bounds is valid by nesting. The rate heuristic of TRIANGLE.md uses the single-ball factors here. Any positive rate is admissible. Use shape two, mean log lower bound $0.422784$, and multiply the gamma lower estimate by the actual $t$ cell width and the weight
$$
\begin{cases}
 0.56418958(\rho_1^2-\rho_0^2)(1-\arccos(\rho_0/2)/\pi),&d=2,\\
 0.62035049((\rho_1^3-\rho_0^3)/2+3(\rho_1^4-\rho_0^4)/16),&d=3.
\end{cases}
$$

The rational constants check uses Machin's identity, the alternating remainder for the cosine up through degree 32 on $[0,\pi]$, and the finite harmonic sum from TRIANGLE.md. Enclose each cosine on the $2^{-16}$ mesh by interval recurrence plus one dyadic unit on each side. Inverse cosines are bracketed by comparing both endpoints to this table, using monotonicity on $[0,\pi]$. Floating square roots, cube roots and inverse cosines in the directed code only supply initial guesses. The decisions are checked by integer inequalities or interval enclosures. The exponential lower bound starts from $[1+x/2^{18}]_+$ rounded down, then squares 18 times rounding down. Real endpoints are scaled by $2^{44}$ and products use signed 128-bit intermediates. Keep assertions enabled.

Two exact rejection controls are in controls.py. With $P=R=k=L=1$, the point $(0,1)$ is exposed but companions in the radius $0.1$ ball around $(4/5,4/5)$ are lost to the blocker. Single-ball availability alone overcounts. With $P=R=1,L=2,k=4/5$, take $p=(99/101,20/101)$ and $q=3p/2$. Again a radius $0.1$ ball is lost. Here $A=1$ makes the fixed-threshold angular contribution vanish identically, exposing the error from dropping the radial band. Both configurations embed in dimension three. Continuity gives the same strict loss on a positive set of exposed directions.

A third control uses the affine envelope $1-x/2$ on the first half of a unit slab and density zero afterward. Its integral is $7/16$. Using the midpoint factor on its own produces $3/8$ and the radial correction supplies exactly the missing $1/16$.

The separate NumPy diagnostic uses spherical quadrature in the union kernel, the factored polynomial for 3D overlaps, and volume coefficients after summation by parts. Its final values exceed the directed floors by about $2.44\times10^{-7}$ and $2.14\times10^{-8}$. This check is numerical. It cannot certify the proof or replace external review.

### Reproduction

Run in this directory with Python 3 and a GNU-compatible C++20 compiler supporting signed 128-bit integers. GNU g++ 14.2.0 and Python 3.12.16 were used. Only the optional diagnostic needs NumPy, tested with 2.3.5.

~~~sh
python3 -B replay.py --smoke
python3 -B replay.py
OPENBLAS_NUM_THREADS=1 python3 -B crosscheck.py
~~~

The first two commands verify the local manifest and run constant and negative controls. The second additionally reproduces both directed full triple terms. The final command is the floating diagnostic. Keep these tests distinct from a replay of the entire matching result. The latter requires all vertex, pair and local-limit evidence.
