# Averaging the longest edge before the final exponential

For the three-dimensional matching constant keep the finite vertex and pair rules of [Gast, v2](https://github.com/jg-codes/random-euclidean-matching/tree/1c5c59bf62e9f159b5d1e90e9112a058f1616f49/v2). This note replaces the **whole** triple term. In particular it includes the effect of freeing the longest edge. [Anonymous, §2](https://github.com/bound-notes/c113b-verification/blob/fb817baeb0c585975766abcf08b2270a9fd19460/PROOF.md) and [PR #1800](https://github.com/teorth/optimizationproblems/pull/1800) suggested looking for stationary points of a cosine along an affine radius. That step is used below. Their separate gain has the same source of length and cannot be added again.

Suppose a triple has successive side lengths $\rho,1,1+\Delta$, the middle length having been scaled to one. If the vertex opposite the longest side leaves the triple, that long side may pay part of the price of leaving. The question is when to use this information. A linear correction made after taking an exponential discards all the higher powers of a nonnegative quantity. Here we retain the correction inside the exponent while bounding its angular mean.

## The old sweep and the points it can set free

Use the notation of [TRIANGLE](../../v2/source/TRIANGLE.md), [STRIP](../../v2/source/STRIP.md) and [LONG_EDGE](../../v2/source/LONG_EDGE.md). In physical units $|xy|=\rho R,\ |xz|=R,\ |yz|=(1+\Delta)R$. Divide distances by $R$, volumes by $v=4\pi/3$ after this rescaling, and set $\lambda=vR^3$. For fixed $\rho$ and proposed layer $t>0$ put
$$
 a=3/4,\quad c=33/50,\quad Y=\min(c,(1+a-a\rho)/2),
 \quad\sigma=1-\rho/2-Y,\quad m=\rho/2+[t-\sigma]_+ .
$$
Use the original thresholds $(m,m,Y+t)$ for all radii. For an index $i$ let $m_i$ denote its threshold and let $r_i$ be its nearest distance, either $\rho$ or one. Define
$$
 b_i=2m_i-ar_i,\quad C_i=\max(1,2m_i),\quad
 B_i=\max(C_i,\min(m_i/(1-c),b_i/(1-a))),
$$
$$
 A_i(k)=\min(B_i,\max(C_i,\min(m_i+ck,b_i+ak))).
$$
Write $C,B,A(k)$ for unions of the three corresponding balls and $X=A_x=A_y$, $Z=A_z$. The sweep tests an outsider $p\in B\setminus C$ at its earliest level $k(p)$, the least of
$$
 k_i(p)=\max((D_i-m_i)/c,(D_i-b_i)/a),\qquad D_i=|i-p|,
$$
over $i$ with $D_i<B_i$. A neighbour in $W_p=B(p,k(p))\setminus A(k(p))$ is sufficient. The conditional success probability in the original argument is at least $\exp(-\lambda\Psi)$ where
$$
 \Psi=|C|+\int_{B\setminus C}\exp(-\lambda|W_p|)\,dp .
$$
This is the ordered insertion inequality of TRIANGLE. We use its stronger version from LONG_EDGE, §§1–3. With $D=D_x$ and $M(D)=\max((1-c)D,((1-a)D+a\rho)/2)$, define
$$
 S=\{1\le D<B_x,\ D_y\ge X(D),\ D_z\ge Z(D),\
             |yz|\ge1+[m-M(D)]_+\}.
$$
The reason for the last test is that when $x$ is the only exit, the internal edge $yz$ gives $\sigma+\Delta$ slack. The test at $x$ can then drop to $\max(\rho/2,m-\Delta)\le M(D)$. At the other vertices inversion of the old radii at $D$ gives the old tests, because the outsider has nearest distance at most $D$. The compensated-price exceptions are those in STRIP and LONG_EDGE. Points of $S$ can serve as witnesses at every step without being tested themselves. The ordered proof now requires a void only on $C\setminus S$ and deletes $S$ from every set of tested locations. The available witness volume for each remaining location can only grow.

Put $q(p)=0$ on $C$ and $q(p)=(11/16)k_x(p)^3$ on $S\setminus C$. Indeed $x$ is the first active index there, and the active ball contains an internally tangent ball of radius $k_x(p)$ at $p$. At most $11/16$ of the volume of the companion ball lies outside the tangent ball by the equal-ball lens formula. Hence the success probability for the new layer is at least
$$
 \exp\left[-\lambda\left(\Psi-\int_S e^{-\lambda q(p)}dp\right)\right]. \tag{1}
$$
This compares exponents before any averaging. Even when $S$ is large, all the savings concern a single layer. Ordering of the internal side lengths is almost sure. Truncation and the local limit are unchanged, since all newly tested distances are bounded when $R$ and $t$ are bounded.

## 1. The operation

Take one normalized reference law $q$. Partition its domain into sets $D_i$ with masses $p_i>0$ and conditional laws $q_i$. For any positive integrand $H$,
$$
 \int H\ \ge\
 \sum_i p_i\exp\!\left(E_{q_i}\log(H/q)\right)
 \ \ge\ \exp\!\left(E_q\log(H/q)\right).
$$
Apply Jensen on each piece, then again over the pieces. Retaining separate scores always helps at the level of the exact moments. Rounded geometric estimates computed separately need their own comparison. The first inequality is sharp given just those conditional scores. Set $H/q$ constant on each piece. Refining nested partitions converges to the integral if they generate the full domain and both $H$ and $\log(H/q)$ have the required integrability, by martingale convergence and Fatou's lemma. Cutting only the radial variable leaves angular averaging in place.

## 2. A closed formula for the existing sweep

Use the integrand in (1), multiplied by $\lambda^{\beta-1}$, $\beta=7/3$. Fix the rectangle's positive reference rate $h$ exactly as chosen in [COVER](../../v2/source/cover/COVER.md). The four pieces have endpoints $0,5/8,5/4,5,\infty$ in the new variable $x$. Use $x=h\lambda$ and $q(\lambda)=h^2\lambda e^{-h\lambda}$. For a cut $[l,r)$ write
$$
 P(t)=e^{-t}(1+t),\qquad \phi(t)=e^{-t}(1+t+t^2/2),
$$
$$
 p=P(l)-P(r),\qquad v=\phi(l)-\phi(r),\qquad
 L=\frac{1}{p}\int_l^r x e^{-x}\log x\,dx.
$$
The conditional mean of $x$ is $2v/p$. Its size-biased transform for a normalized volume $w$ is
$$
 f(w)=\frac{\phi(l z)-\phi(r z)}{v z^3},\qquad z=1+w/h.
$$
This is a Laplace transform of a probability distribution. In particular $f(0)=1$, it is decreasing and convex, and $f$ is nonnegative. Replace the old size-biased gamma transform throughout the upper sweep $F$ and the saved volume $G$ by this same $f$. An individual cut contributes at least
$$
 h^{-7/3}\,p\,e^{L/3}
 \exp\!\left(\frac{2v}{p}\left(1-\frac{F-G}{h}\right)\right).
$$
All the angular and witness choices correspond to one common lower integrand. Sum these contributions. This replaces the whole triple term. Adding the finest existing value or a separately integrated long-edge gain would double count.

For the first moment of the log, an antiderivative is
$$
 J(t)=\operatorname{Ei}(-t)-e^{-t}-(1+t)e^{-t}\log t.
$$
Its endpoints are $J(0)=\gamma-1$ and $J(\infty)=0$. Thus $L=(J(r)-J(l))/p$. All cut constants are computed just once. The same principle works in the planar sweep for $\beta=5/2$, changing $L/3$ to $L/2$ and using dimension two in the geometric slope. The planar computation in this release instead uses Gupta’s estimates.

## 3. A slope that needs only convexity

This also simplifies the proof of the radial reduction in [COVER](../../v2/source/cover/COVER.md). On a slab $k\le k'\le K$, let $V$ be the lower normalized companion volume before the growth factor, $w_-\le V\le w$. The true volume is at least $V(k'/k)^d$. Put $x=(k'-k)/(K-k)$, $a=d(K-k)w_-/k$. Then
$$
 f(V)-f(V(k'/k)^d)
 \ge f(V)-f(V+ax)
 \ge f(w)-f(w+ax)
 \ge x\{f(w)-f(w+a)\}.
$$
The first step uses convexity of the power. The second uses monotonicity of the increments of a convex function. The third is the secant inequality. This permits exactly the lower slope $b=f(w)-f(w+a)$ in the existing radial correction. It lies between zero and $f(w)$. The upper sector loss, nonincreasing coefficient and orientation arguments of COVER otherwise remain unchanged. This works for every nonnegative decreasing convex transform.

## 4. A separate gain from exact spheres

For a point at distance $D$ from the active center and a companion radius $k\le D$, the active ball has radius $D$. At distance $s\le k$ from the point, the fraction of directions outside that ball is $1/2+s/(4D)$. The radial density in the companion ball is $3s^2/k^3$. Thus the available volume satisfies the sharper bound
$$
 |W_p|\le Q(D)=k(D)^3\left(\frac12+\frac{3k(D)}{16D}\right)
 \le\frac{11}{16}k(D)^3.
$$
This is the same single-ball spherical calculation used for the opposite comparison in COVER. Here an upper bound is needed. The angular event from LONG_EDGE ensures the other two centers cannot take precedence on the shell. Inside the true core the cost is zero and any nonnegative majorant is conservative.

**Average the volume before paying the transform.** In the shell put $k(D)=\max(0,(D-m)/c,(D-b)/a)$ with $m,b\ge0$. Every retained radial interval $[\ell,u]$ has $1<u\le B_x$. If $C_x=1$ the definition of $B_x$ implies both affine radius caps are at least $u$. If $C_x=2m>1$, both caps are already at least $2m$ because $c\ge1/2$ and $2m\ge\rho$. Thus $k(D)\le D$ throughout.

In volume coordinate $y=D^3$, the function $g(y)=k(D)^3$ is convex. Each constituent $(D-b)_+^3$ has derivative $(1-b/D)_+^2$ with respect to $y$, and a maximum preserves convexity. Further,
$$
 Q=\tfrac12g(y)+\tfrac3{16}\,y\{g(y)/y\}^{4/3}
$$
is convex by the perspective of a convex increasing power, evaluated at $g(y)$. Consequently the average of $Q$ is at most the arithmetic mean of its endpoint values. With a single angular lower mass valid throughout the radial interval, Jensen and monotonicity permit
$$
 \frac1{u^3-\ell^3}\int_\ell^u f(Q(D))\,d(D^3)
 \ \ge\ f\left(\frac{Q(\ell)+Q(u)}2\right).
$$
Upper enclosures of the endpoint values suffice. This improves the use of an upper companion cost at the far endpoint alone. It applies to the original unstratified gamma trials as well. In a radial bin partly in the true core, use the same majorant everywhere since the actual cost on the core is zero.

## 5. Computing the amount set free

Let $\rho\in[r,R_+]$, $D\in[l,u]$, with $l\ge1$ and $u$ no larger than a lower bound for $B_x$. The angular test from LONG_EDGE gives three upper limits on pairwise dot products of independent uniform directions toward $y,z,p$,
$$
 A=\frac{1+\rho^2-L^2}{2\rho},\quad
 U=\frac{D^2+\rho^2-X(D)^2}{2D\rho},\quad
 V=\frac{D^2+1-Z(D)^2}{2D},
 \qquad L=1+[m-M(D)]_+ .
$$
The first test implies $|yz|\ge1$. The unconditional probability of the latter ordering alone is $(2+\rho)/4$. Divide the unconditional lower mass by the upper probability $(2+R_+)/4$. This is important because the gamma calculation averages over admissible orientations.

Here are the lower estimates used on a radial interval. For $A$ insert the lower endpoint $r$ and an upper $L$, using monotonicity for $L\ge1$. For $U$ use
$$
 \frac{r}{2u}-\frac{e(2l+e)}{2lr},\qquad e=[X_+(l)-l]_+,
$$
and for $V$ put one in place of $r$ and use $Z_+$ instead of $X_+$. These follow since the radius minus $D$ is nonincreasing. Sort the three resulting cosine bounds, clipped to $[-1,1]$, as $A',u',v'$. Permuting the three directions realizes any permutation of the cosines. Use the spherical primitive in TRIANGLE for the caps with thresholds $C'=-u',D'=-v'$ and mutual dot product at most $A'$, as in LONG_EDGE §5. Keep also the two elementary lower bounds on four times the unconditional mass,
$$
 (1+A')[-C'-D']_+,\qquad
 (1-D')(1+A')-(1+C')\min(1-D',1+A').
$$
For the second, remove the $C'$ cap test, then subtract an upper bound on the violations by conditioning on the first direction. That bound applies for every separation, including tangencies.

Multiply the angular lower bound after conditioning by $u^3-l^3$. For intervals wholly in the core take $q=0$. Otherwise take an upper $k_x$ from $u$ and lower $m,b_x$, clipped to $[0,u]$, and take the smaller of $(11/16)k_x^3$ and the endpoint average in §4. The clipped value is valid on the shell since $k_x\le D$, and any nonnegative $q$ is conservative for an actual core point. Summing these volumes times lower endpoints of $f(q)$ gives the lower $G$.

## 6. Minimizing along the possible radii

For a radius function with slopes at most $a<1$, put $e=[R_+(\ell)-\ell]_+$ and $w=e+(1-a)\ell$. Then $R(D)\le aD+w$ on $[\ell,h]$. Consider the threshold
$$
U(L,D)=\frac{L^2+D^2-R(D)^2}{2LD},\qquad L\ge r>0.
$$
Using the line in place of the radius lowers this threshold. For the line, shrink $L,D$ together by the factor $\max(r/L,\ell/D)$. This can only lower the value, because after canceling the common scale we have increased the nonnegative intercept after scaling. Either $L=r$ now or $D=\ell$. In the second case the line there is at least $\ell$, so lowering $L$ to $r$ helps again. The minimum over both variables is consequently
$$
\frac{(r^2-w^2)/D_*+(1-a^2)D_*-2aw}{2r},
\qquad D_*=\operatorname{clamp}_{[\ell,h]}
 \sqrt{\frac{[r^2-w^2]_+}{1-a^2}} .
$$
For $U,V$ take the better of these bounds and §5. A radius has slope at most $c$ after the $c$ line falls below the $a$ line. It is constant when the core dominates throughout the interval. Use these choices only if the corresponding interval comparisons are decisive. Keep the larger joint mass from §5 and from the improved bounds, since the finite-precision angular estimate itself need not be monotone.

For $A$ the relevant requirement is $1+[m(\rho,t)-M(D,\rho)]_+$. Write $r\le\rho\le R$, $t\le T$, $D\ge\ell$. Throughout a retained interval, $m\ge M(D,\rho)$ by the preceding cap inequalities. Also $M(D,\rho)\ge\rho/2$, so $m=\rho-1+Y(\rho)+t$ there, including equality. Its slope in $\rho$ is at least $1-a/2$. The slope of $M(\ell,\rho)$ is at most $a/2$. Hence
$$
 m(\rho,t)-M(D,\rho)\le m(R,T)-M(\ell,R)-(1-a)(R-\rho).
$$
For $a=3/4$ this gives a supporting line of slope $1/4$. Use the stationary-point rule for that line, with variable $\rho\in[r,R]$ and other side equal to one. The old alternatives stay available through a maximum. Only the stationary-point rule for one variable is needed here.

## 7. Numerical specification

As in [TRIANGLE](../../v2/source/TRIANGLE.md) and [COVER](../../v2/source/cover/COVER.md), the exterior differential is $v^{-1/3}\,d(\rho^3)(2+\rho)\,dt/4$ with $v=4\pi/3$. The symbol $v$ here is the ball volume, distinct from the interval mass in §2. Use the same downward-rounded mesh as COVER. The first $\rho$ interval and layers beyond three are omitted. These are nonnegative contributions. For the sweep upper bound $F$ use the three alternatives in COVER, including its endpoint maxima over the remaining slabs, with §3 for the radial slope. The minimum of the three upper bounds is still an upper bound. The original rate update simply chooses $h>0$ and requires no optimality claim. Subtract the saved volume $G$ from §5 using the **same** $h$ and the **same** interval transform as for $F$. For that integral split the interval from one to the lower core radius into 49 bins, and from there to the lower outer radius into 196 bins. Apply the argument separately for each of the four gamma intervals. Sum the four resulting lower bounds.

[The program](spatial.cpp) uses the [directed arithmetic of v2](directed.hpp) at scale $2^{44}$. [The constants check](intervals.py) encloses $v$, $2v/p$ and $p\exp(L/3)$ of §2 at both 224 and 320 bits with Arb. The columns in the code are the two limits of integration followed by the floors of those three numbers in dyadic units. A right limit of $-1$ encodes infinity. For the divisor and the mean enclose the true value between the stored integer and its successor. Use the lower endpoint for the prefactor. To obtain $h^{-7/3}$, certify a candidate inverse cube root $r\ge0$ by checking $r^3h\le 1$, then divide downwards twice by $h$. The floating estimate merely supplies a starting value for $r$.

For $\phi$ on $[0,40]$ tabulate at step $2^{-14}$. Evaluate the alternating series for $e^{-x/64}$ through degree 14. The error is at most $(5/8)^{15}/15!<2^{-44}$. Enclose the remainder and square six times. The linear interpolation allowance is $2^{-31}$ since
$$
 |\phi''(x)|=|(x^2/2-x)e^{-x}|\le1.
$$
Indeed $xe^{-x}$ and $x^2e^{-x}/2$ both lie in $[0,1]$. Evaluate the left endpoint for an upper bound and the right for a lower one. For the tail use $0\le\phi(x)\le\phi(40)<2^{-44}$, certified by a partial sum for $e^{40}$. The final exponential uses the downward routine of v2.

The four grid parameters are $384,224,12,32$, in the order of COVER. The sum covers 1,413,428 rectangles and gives **$365378453744824/10^{17}$** before the new [contact correction](../CONTACTS.md). That correction uses the reference sweep pointwise, before the averaging in this note, so the use of four gamma intervals does not multiply the correction by four.

~~~sh
python3 -IB v3/recompute.py --full --part strata
~~~

This command starts from the repository root and checks the rectangle count and numerator. It can take hours. The smaller example with parameters $32,28,4,8$ gives $339283713543636/10^{17}$ and is selected with **--small**.
