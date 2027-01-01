# Exact angular integration for the three-dimensional vertex bound

Use the capped vertex price and the triple charge in TRIANGLE.md with

$$
a=\tfrac34,\qquad c=\tfrac{33}{50},\qquad B=2c-1=\tfrac8{25}.
$$

All prices in the same inequality use these parameters. The deterministic proof needs $0<a<1$ and $1/2<c<1$. The vertex calculation also has $0<B<a$. For the angular monotonicity used below and in the repeated-failure calculation,

$$
\max_{s\in\mathbb R}(s^2-h_s^2)
 =\frac{(1-a+x)^2}{1-a^2}
 \le \frac{(57/100)^2}{7/16}<1,
 \qquad h_s=1-x/a+(s-1)/a.
$$

The main and base integrals of ENDPOINT.md are unchanged apart from the parameters. With 120 Simpson panels on each axis and the same fourth-derivative enclosures, the directed bounds are

$$
I_{\rm main}>0.09926038871729,\qquad
I_{\rm base}<0.03945733582574.
$$

The factor $m_3=\Gamma(4/3)/(2(4\pi/3)^{1/3})$ exceeds $0.27698013918254510235$.

## Averaging the overlap before taking the power

In the coordinates of CUT3.md let $e$ be the nearest point after scaling the nearest distance to one. For $0<x<B$ put $b=1-x/a$, and let $1<s<1+x/(1-a)$. For the uniform direction $u$, define $W$ and $G$ as the parts outside the unit ball of the balls with centers and radii $(e,b)$ and $(su,h_s)$ respectively. Use volumes divided by $4\pi/3$. Denote their volumes by $W_0,V_s$ and that of their intersection by $J(u)$. Let $E$ be the eligible event $|su-e|\ge h_s$ and put $Q=1+W_0+V_s$, $p=7/3$. Then the positive correction to the first moment is

$$
I_{\rm cut}=4\int_0^B\int_1^{1+x/(1-a)}
 s^2\,\mathbb E_u[\mathbf1_E f_Q(J(u))]\,ds\,dx,
\qquad f_Q(j)=(Q-j)^{-p}-Q^{-p}.
$$

For any $F\ge\mathbb P(E)$ in $(0,1]$, with $\overline J=\mathbb E_u[\mathbf1_E J(u)]$, convexity gives

$$
\mathbb E_u[\mathbf1_E f_Q(J(u))]
\ \ge\ F f_Q(\overline J/F).
$$

Indeed, add a point mass at zero of weight $F-\mathbb P(E)$ to the distribution restricted to $E$, then normalize by $F$. This uses $f_Q(0)=0$. The right side increases with $\overline J$ and decreases with $Q$. It also decreases with $F$, by convexity along rays from zero. Thus we can use a lower bound for $\overline J$ and upper bounds for $Q,F$.

## The spherical integral

Write a witness as $tw\in W$ with $w$ a direction. Its polar coordinate $d=e\cdot w$ satisfies $C<d<1$, where

$$
1<t<1+b,\qquad C=\frac{1+t^2-b^2}{2t}.
$$

For fixed $t,w$, the required directions $u$ satisfy

$$
e\cdot u\le A=\frac{s^2+1-h_s^2}{2s},\qquad
w\cdot u\ge D=\frac{s^2+t^2-h_s^2}{2st}.
$$

Since $h_s\le s$ and $s^2-h_s^2<1$, we have $0<A\le D$ by differentiation in $t\ge1$. When $D\ge1$ the allowed fraction is zero. Otherwise write $\alpha=\arccos A$, $\beta=\arccos D$. The fraction $L(d)$ is the part of the spherical cap of radius $\beta$ about $w$ outside the cap of radius $\alpha$ about $e$, divided by $4\pi$. By integrating in the witness coordinates, including its azimuth,

$$
\overline J=\frac32\int_1^{1+b}t^2 K(A,D,C)\,dt,
\qquad K(A,D,C)=\int_C^1 L(d)\,dd .
$$

Set $q=AD$, $r=\sqrt{(1-A^2)(1-D^2)}$. At $d\ge q+r=\cos(\alpha-\beta)$ the smaller cap lies inside the larger one. At $q-r<d<q+r$ use the spherical lens formula in CUT3.md,

$$
L(d)=\frac{A X + D(Y-\pi)+Z}{2\pi},
$$

where

$$
\cos X=\frac{D-Ad}{\sqrt{(1-A^2)(1-d^2)}},\quad
\cos Y=\frac{A-Dd}{\sqrt{(1-D^2)(1-d^2)}},\quad
\cos Z=\frac{d-q}{r}.
$$

Write $g=\sqrt{r^2-(d-q)^2}$. Direct differentiation gives $X'=(A-Dd)/((1-d^2)g)$, $Y'=(D-Ad)/((1-d^2)g)$ and $Z'=-1/g$, so

$$
L'(d)=-\frac{g}{2\pi(1-d^2)}.
$$

For $0<A<D<1$ and $q-r<C<q+r$, integrate by parts using $L(q+r)=0$ to obtain

$$
K=\frac{1}{2\pi}\int_C^{q+r}
 \frac{(d-C)\sqrt{r^2-(d-q)^2}}{1-d^2}\,dd.
$$

Let $\theta=\arccos((C-q)/r)$. For $k>|z|$,

$$
\begin{aligned}
T(k,z)&=\int_0^\theta\frac{z^2\sin^2 v}{k-z\cos v}\,dv\\
 &=k\theta+z\sin\theta-\sqrt{k^2-z^2}
 \arccos\left(\frac{k\cos\theta-z}{k-z\cos\theta}\right).
\end{aligned}
$$

To check the identity, the derivative of the arccosine with respect to $\theta$ is $\sqrt{k^2-z^2}/(k-z\cos\theta)$, and both expressions vanish at zero. Using $d=q+r\cos v$ and the decomposition

$$
\frac{2(d-C)}{1-d^2}=\frac{1-C}{1-d}-\frac{1+C}{1+d}
$$

yields the closed form evaluated in the program,

$$
K=\frac{(1-C)T(1-q,r)-(1+C)T(1+q,-r)}{4\pi}.
$$

Here $\sqrt{(1-q)^2-r^2}=D-A$ and $\sqrt{(1+q)^2-r^2}=D+A$. If the strict hypotheses of this formula are not certified, zero remains a valid lower bound, including the case $C\le q-r$.

## Directed lower sum

Divide $[0,B]$ into 400 equal intervals $[x_0,x_1]$ and omit the first interval. For each remaining interval use 320 equal intervals $[s_0,s_1]$ from one to $1+x_0/(1-a)$ and 180 equal intervals $[t_0,t_1]$ from one to $1+b(x_1)$. The last $t$ interval receives zero by the endpoint rule. These restrictions only discard nonnegative integrands.

Use $A$ at $(x_0,s_1)$, $D$ at $(x_1,s_0,t_1)$, and $C$ at $(x_1,t_1)$. For fixed $t$, each of $A,D$ increases with $x$ and decreases with $s$, since the candidate ball grows by containment as $s$ increases along a ray. Also $D$ increases with $t$ as shown above, and $C$ increases with both $x,t$. The substitutions enlarge the excluded cap, shrink the included cap, and reduce the witness range. Every value of $K$ so obtained is therefore a lower bound over the cell. Multiply each by $(t_1^3-t_0^3)/2$ and sum to bound $\overline J$ from below.

Bound $Q$ from above at $(x_0,s_1)$ by the two-ball volume formula of CUT3.md. The eligible fraction $(1+A)/2$ is at most $F=1-b(x_1)^2/4$, its value at $(x_1,1)$. Apply the convex lower bound and multiply by $4(x_1-x_0)(s_1^3-s_0^3)/3$. Using 96-bit Arb real balls, the sum gives

$$
I_{\rm cut}>0.00107575577122367.
$$

As a comparison within the same grid, the tangent $pQ^{-p-1}\overline J$ gives $0.00106728254951338$ rounded down. Use the larger bound once. The repeated-failure term comes from a distinct term of the counting identity in ENDPOINT.md.

For replay, run the endpoint and angular scripts with python-flint 0.9.0. The optional numerical check of the lens formula integrates the admitted azimuth at fixed $e\cdot u$ directly, without using the spherical triangle formula. It is separate from the directed proof.

