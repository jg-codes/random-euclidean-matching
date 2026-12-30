# A three-dimensional overlap bound from spherical caps

Run `python3 -B cut3.py` with python-flint 0.9.0. This computation uses no numerical term from the earlier three-dimensional matching submission.

## Normalization and first-moment correction

Let $v=4\pi/3$. For nearest distance $R$ in the unit intensity Poisson process, $vR^3$ is exponential with mean one. The scale converting the normalized vertex expression to a contribution per point is

$$\frac{\mathbb E R}{2}=\frac{\Gamma(4/3)}{2v^{1/3}}>0.27698013918254510235.$$

Use the nearest-point coordinates in the vertex calculation. Lengths are divided by $R$, the nearest point is $e$, and $|e|=1$. At layer $0<x<13/50$, take $a=7/10$, $b=1-x/a$, $m=1+x/(1-a)$ and $h_s=b+(s-1)/a$. Write $D=\{|z|>1\}$, $W=D\cap B(e,b)$ and $F=D\cap B(su,h_s)$, where $1<s<m$ and $u$ is a uniform direction on the unit sphere. Denote by $W_0,V_s,J$ the volumes of $W,F,W\cap F$ divided by $v$. Put $Q=1+V_s+W_0$ and $p=7/3$.

The candidate $su$ is eligible when $|su-e|\ge h_s$. Given $vR^3=\lambda$, the probability of a void in $F$ and a witness in $W$ is $e^{-\lambda V_s}-e^{-\lambda(V_s+W_0-J)}$. The upper estimate for the first moment uses $J=0$. Consequently the positive overlap correction is

$$I_{\rm cut}=4\int_0^{13/50}\int_1^m s^2\,\mathbb E_u\left[\mathbf1_{|su-e|\ge h_s}\left((Q-J)^{-p}-Q^{-p}\right)\right]ds\,dx.$$

The coefficient follows from insertion with density $3\lambda s^2ds$ and the gamma law of shape $4/3$ after weighting by $R$. By convexity the difference is at least $pQ^{-p-1}J$. We therefore need only the angular mean of the overlap, restricted to eligible directions.

## Spherical geometry

Write $z=tw\in W$ with $w$ a direction and $c=e\cdot w=\cos\delta$. Its normalized volume element after integrating the azimuth about $e$ is $(3/2)t^2dt\,dc$. It satisfies

$$1<t<1+b,\qquad c>\frac{1+t^2-b^2}{2t}.$$

For fixed $z$ the eligible directions that put $z$ in $F$ form the cap about $w$ of radius $\beta$ minus the cap about $e$ of radius $\alpha$, with

$$A=\cos\alpha=\frac{s^2+1-h_s^2}{2s},\quad B=\cos\beta=\frac{s^2+t^2-h_s^2}{2st}.$$

When $B\ge1$ the first cap is empty. Otherwise $0<A\le B<1$. Indeed the maximum over $s$ of $s^2-h_s^2$ is $(1-a+x)^2/(1-a^2)\le0.56^2/0.51<1$, so $B$ increases with $t\ge1$. The desired fraction of the sphere increases with $\beta$, decreases with $\alpha$, and increases with $\delta$. For the last property fix the first cap radius and reflect the sphere in the plane bisecting the nearer and farther choices of $w$. The reflection exchanges the moving caps. On the half containing the nearer axis, both its cap indicator and the fixed cap indicator are at least their reflected values, so the intersection area is larger for the nearer choice.

The fraction is zero if $\delta\le\alpha-\beta$, and $(1-B)/2$ if $\delta\ge\alpha+\beta$. In the partial overlap case let $X,Y,Z$ be the angles at $e,w$ and an intersection point of the two boundary circles, respectively. By the spherical cosine law,

$$\cos X=\frac{B-Ac}{\sin\alpha\sin\delta},\quad
\cos Y=\frac{A-Bc}{\sin\beta\sin\delta},\quad
\cos Z=\frac{c-AB}{\sin\alpha\sin\beta}.$$

The intersection area equals the sum of the two cap sectors $2X(1-A)+2Y(1-B)$ less twice the spherical triangle area $X+Y+Z-\pi$. One way to see the subtraction is to split the lens on its common chord along a great circle and use signed sector segments. The two signed triangles removed together form the two congruent triangles with vertices at the cap centers and one boundary intersection. Subtracting the intersection from $2\pi(1-B)$ and dividing by $4\pi$ gives the fraction

$$\frac{AX+B(Y-\pi)+Z}{2\pi}.$$

## Lower sum

Use $n=40$ equal intervals for $x$, omitting the first. On an interval $[x_0,x_1]$ use $n$ equal intervals for $s$ up to $m(x_0)$ and $n$ for $t$ up to $1+b(x_1)$, both starting at one. For each $t$ interval $[t_0,t_1]$ the cosine lower endpoint for the witness is largest at $t_1,b(x_1)$. Partition from that largest endpoint to one into $n$ equal intervals. Using the largest $c$ of each interval gives the smallest separation. The interval touching $c=1$ contributes zero by this rule.

For $s\in[s_0,s_1]$ use $A$ at $s_1,x_0$ and $B$ at $s_0,x_1,t_1$. These enlarge the excluded cap and shrink the target cap. Indeed both cosines increase with $x$ and decrease with $s$ at fixed $x$, since the sign of the latter derivative for $B$ is the sign of

$$(1-a+x)^2-(1-a^2)s^2-a^2t^2<0,$$

and $A$ is the case $t=1$. The bound on $B$ as $t$ increases was proved above.

For $Q$ use $s_1,x_0$, since the candidate ball grows by containment as $s$ increases along a ray, and both balls grow as $x$ decreases. The normalized volume for a ball of radius $h$ at distance $s$, outside the unit ball, is

$$h^3-\frac{(1+h-s)^2\left[s^2+2s(1+h)-3(1-h)^2\right]}{16s}.$$

This follows by integrating the two spherical caps of the intersection, or subtracting their combined volume from the ball volume. Here $|1-h|<s<1+h$, as $0\le s-h<1$ and $s\ge1$. Integrate the factors $s^2ds$ and $(3/2)t^2dt$ exactly on each interval. Ambiguous branch tests in the cap calculation may always be replaced by zero. Every retained quantity is enclosed with 96-bit Arb arithmetic. This gives

$$I_{\rm cut}>0.00058427090829792159.$$

The gain corrects the expected number of bad points in the presence of a witness. The repeated-point correction uses a distinct term in the counting identity and can be added to it.
