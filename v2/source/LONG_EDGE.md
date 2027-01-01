# Let the longest internal edge pay its own slack

An addition to the layer bound. All triangle lengths are normalized by the middle side. See [the original sweep](TRIANGLE.md), [compensation](STRIP.md) and [the new integration of that sweep](cover/COVER.md).

## 1. Which endpoint can spend the slack?

Label the triple by $|xy|=\rho<|xz|=1<|yz|=1+\Delta$. Use $0<\rho<1$, $a,c$ from the ledger and
$$
Y=\min(c,(1+a-a\rho)/2),\quad \sigma=1-\rho/2-Y,\quad m=\rho/2+[t-\sigma]_+ .
$$
Here $[x]_+=\max(x,0)$ and $t>0$ is a proposed layer of the triple charge. The old thresholds are $(m,m,Y+t)$ for $x,y,z$. Replace only the first one by
$$
m'_x=\rho/2+[t-\sigma-\Delta]_+=\max(\rho/2,m-\Delta).
$$

If $x$ is the only vertex paired outside, $yz$ is matched and its internal slack is at least $\sigma+\Delta$. If $y$ exits alone the internal edge is $xz$, so only $\sigma$ is certain. If $z$ exits, including the case of three exits, its test alone pays the layer. The common half-distance protection still applies at every exiting vertex. Compensated prices follow STRIP.md. A pair-endpoint replacement at an active triple forces $t<\sigma$ for any contributing layer, hence the pair-endpoint thresholds there reduce to $\rho/2$. When a third vertex has to pay for a discarded triple, the surplus and the old cap on its credit remain valid because $Y+t$ is unchanged. The restriction to one endpoint matters. On 0, 2, 3, 7 the symmetric proposal asks for 6.02 while 6 is optimal at the spatial parameters.

For one fixed matching, the amount available to the triple after allocating edge budgets is at least every certified $t$. It therefore pays the length of the set of those layers. The calculation does not assume this set is an interval.

## 2. A deterministic region of free witnesses

Use the **old** $m_i$ for all geometric radii, $r_x=r_y=\rho$, $r_z=1$. Put
$$
b_i=2m_i-ar_i,\quad C_i=\max(1,2m_i),\quad
B_i=\max(C_i,\min(m_i/(1-c), b_i/(1-a))),
$$
$$
A_i(k)=\min(B_i,\max(C_i,\min(m_i+ck,b_i+ak))).
$$
Write $C,B,A(k)$ for unions of the corresponding open balls at the three labeled points. Write $X(k)=A_x(k)=A_y(k)$ and $Z(k)=A_z(k)$. Old shell points have levels
$$
k(p)=\min_{i:D_i<B_i}\max((D_i-m_i)/c,(D_i-b_i)/a),\qquad D_i=|p-i|.
$$
An old shell point needs a companion within $k(p)$. Its old available set is $W_p=B(p,k(p))\setminus A(k(p))$, with volumes divided by the unit ball volume $v$.

For a proposed free location $p$ let $D=|p-x|$ and
$$
M(D)=\max((1-c)D,((1-a)D+a\rho)/2).
$$
Define $S$ by the simultaneous conditions
$$
1\le D<B_x,\quad |p-y|\ge X(D),\quad |p-z|\ge Z(D),\quad
|yz|\ge 1+[m-M(D)]_+ .
$$
These locations do not violate isolation. Their nearest distances are at most $D$ because of $x$. At $y,z$ the inequalities invert the old sweep and assure the old thresholds. At $x$ we have $\rho/2\le M(D)\le D/2$ and $m'_x\le M(D)$. Either the cap or the ordinary test proves the guard immediately. The marked-edge and replacement exceptions are precisely those handled in Section 1. Membership depends only on the inserted locations.

A location of $S$ in the old shell has $k=k_x(p)<D$, since its other active levels are at least $D$ and $C_x\le D<B_x$. Hence $X(k)=D$. The old ball centered at $x$ contains a radius-$k$ ball internally tangent at $p$. The volume of $W_p$ is at most the part of $B(p,k)$ outside that tangent ball. By the equal-ball intersection formula this is at most
$$
q(p)=\begin{cases}
0 & p\in C,\\
0.61 k^2 & p\notin C,\ d=2,\\
(11/16)k^3 & p\notin C,\ d=3 .
\end{cases}
$$
In the plane $1/3+\sqrt3/(2\pi)<0.61$. The core case records the loss of a unit void integrand, without defining a companion there.

## 3. Combining two lower estimates safely

Fix scale $\lambda=vR^d$ and an orientation. The old exponent from equation (1) of TRIANGLE.md is $-\lambda\Psi$ where
$$
\Psi=|C|+\int_{B\setminus C} e^{-\lambda|W_p|}\,dp.
$$
Keep all points in $S$ available as witnesses from the start. Only $C\setminus S$ must be empty. Use the same ordered layers with $A(k)$ replaced by $A(k)\setminus S$ and omit all requirements on $S$. At each step the old witness set is contained in the new one. The insertion argument still works because inserting a free witness can only help the other tests. The layer volumes only decrease, so the mesh error bound still vanishes. All remaining tested locations have the same old sufficient conditions. Consequently
$$
P_{\rm new}\ge e^{-\lambda\Psi}\exp\left(\lambda\int_S e^{-\lambda q(p)}dp\right)
\ge e^{-\lambda\Psi}+\lambda e^{-\lambda\Psi}\int_S e^{-\lambda q(p)}dp .
$$
COVER.md integrates a lower bound for the **first** term. Here we integrate only the second. There is no subtraction of two lower bounds and no claim that the underlying success events are disjoint. The inequality is pointwise before applying any Jensen bound or averaging. For bounded $R,t$ the normalized outer radius $B_z$ bounds both the tested distances and levels, with one additional $B_z$ sufficient for companions. Use the finite price truncation in STRIP.md and the ordered insertion limit of DUAL.md. Remove the cutoffs by monotone convergence of nonnegative credited layers.

## 4. Integrating the new summand

With radial variables $\rho,D,t$, the outside measure is $v^{-1/d} d(\rho^d)\,d(D^d)\,dt$ times the **unconditional** mass of the three admissible directions. The original two insertions give $\lambda^{1+1/d}d\lambda$, and the extra insertion contributes a factor $\lambda$. Labeling by the ordered sides gives each triple exactly once. For each fixed admissible orientation use gamma shape three and any rate $h>0$. Jensen applied to the exponential gives
$$
\int_0^\infty\lambda^{2+1/d}e^{-\lambda(\Psi+q)}d\lambda
\ \ge\ 2h^{-(3+1/d)}\exp\{\psi(3)/d+3[1-(F+q)/h]\},
\qquad
F=|C|+\int_{B\setminus C}\left(\frac h{h+|W_p|}\right)^4dp .
$$
The fourth power comes from the expectation of $\lambda e^{-\lambda w}$. Integration by parts gives $\psi(3)=\psi(2)+1/2>0.922784$ by TRIANGLE.md. The program takes the maximum of four valid lower bounds after bounding $F$ uniformly in orientation.

For $X=X(k),Z=Z(k)$ an upper volume is
$$
H(k)=2X^d+Z^d-I(X,X,\rho)-I(X,Z,1).
$$
The two overlaps share the $x$ ball. Subtracting these two is valid by inclusion and exclusion since the omitted $yz$ overlap dominates the triple intersection. To bound from above over a cell, enlarge each radius first, then use the largest $\rho$ in the overlap at $xy$. The normalized intersection $I$ is evaluated downward. Use suffix minima of upper volumes at the knots.

For the shell, rotation of a cap by $s$ turns costs at most $s$ in normalized area. For two centers separated by $l$ at distances at least $P,Q\ge1$ from the shell point, the half-angle sine is at most $l/(2\sqrt{PQ})$, by the cosine rule. On $[0,1/2]$, $\arcsin u\le \pi u/3$. Thus the weak form of the rotation bound in TRIANGLE.md gives
$$
|W_p|\ge k^d\left(\tfrac12-\tfrac{\rho}{6X}-\tfrac1{6\sqrt{XZ}}+\ell\right),
\qquad
\ell=\begin{cases} k/(3\pi Z)&d=2,\\ 3k/(16Z)&d=3.\end{cases}
$$
For each slab take the lower knot for $k$ and lower radii there for the rotation denominators. For $k/Z(k)$ use that the quotient is nondecreasing on the constant and affine branches, taking an upper $Z$ at the lower knot. Levels start no earlier than $1/(2c)$ and end by $B_z$. With upper factors $f_i$ for the fourth powers, take suffix maxima. Then $F\le H_0+\sum_i f_i(H_{i+1}-H_i)$ by summation by parts since each coefficient of an individual volume is nonnegative.

## 5. Joint angles and directed rounding

With directions from $x$ toward $y,z,p$, the three pairwise cosines must be at most
$$
A=\frac{1+\rho^2-L^2}{2\rho},\qquad
u=\frac{D^2+\rho^2-X(D)^2}{2D\rho},\qquad
w=\frac{D^2+1-Z(D)^2}{2D},
\qquad L=1+[m-M(D)]_+.
$$
These inequalities already impose the longest-side ordering. Any permutation of the three thresholds is equivalent by relabeling independent uniform directions. Truncate to $[-1,1]$ and sort. A threshold of $-1$ gives zero mass. A simple lower bound for the three resulting individual fractions $f,g,j$ is $f[g+j-1]_+$ by pairwise independence and the union bound conditional on the first event.

In the plane fix the last direction. Relative to its antipode the first two angles, in half-turns, lie in $[-g,g]$ and $[-j,j]$. Their absolute difference must lie in $[s,2-s]$, $s=1-f$. Subtracting the overhang and the opposite corner gives mass
$$
\big([g+j-s]_+^2-[|g-j|-s]_+^2-[g+j+s-2]_+^2\big)/4.
$$
This remains valid for widths exceeding a hemisphere. Each width uses a lower inverse cosine as in TRIANGLE.md. The admissible set increases with every width.

In space name the sorted cosine bounds $A,u,w$ and set $C=-u,E=-w$. Fix the antipode of the last direction. The remaining two directions are in caps with thresholds $C,E$ and must have mutual dot product at most $A$. The spherical primitive of TRIANGLE.md applies with its $D=E$ for either sign of $C$. Its integration by parts on the partial-overlap interval uses only $-1<C<1$, and the cap area difference is still $[A-E]_+(1-C)/4$. At or above the top of the interval the latter suffices. Below the partial interval one can drop the $C$ test, obtaining $(1-E)(1+A)/4$, and subtract at most $(1+C)\min(1-E,1+A)/4$ for the removed region by conditioning on the first direction. This lower estimate is used in that branch. Endpoint cases use the same bounds by continuity or the elementary bound. The option --simple uses only the elementary bound in both dimensions.

On a cell $\rho\in[r,R]$, $D\in[l,h']$, increasing $\rho$ increases $m,b_x$ and decreases $Y$. Upper and lower radii follow from the corresponding corners in $\rho,t$. The code takes an upper $m$ and lower $M$ for $L$. For $L\ge1$ the first cosine bound increases with $\rho$. The functions $X(D)-D,Z(D)-D$ are nonincreasing. With $e=[X_+(l)-l]_+$, a lower second cosine is $r/(2h')-e(2l+e)/(2lr)$. For the third replace $r$ by 1 and use $Z_+(l)$. The range of integration ends at a lower $B_x$. A core bin is entirely below a lower $C_x$ and ambiguous bins pay the shell penalty. Bound $k_x$ above using $h'$ and lower $m,b_x$, clipping at $h'$ when computing $q$. All three cosine thresholds round down.

The mesh in gain.py uses $U=10^8$ for lengths and volumes and $10^{22}$ for the exponential and inverse power. The $\rho$ bins have nominal width $1/n$, skipping the first one. Layer knots are $2i^2/n^2$ up to 2. Omissions cost only nonnegative terms. The old level mesh uses $m$ intervals, separate from the threshold variable. The $D$ mesh uses $j$ shell and $\max(1,\lfloor j/4\rfloor)$ core bins where present. Upper factors round up and lower contributions down with integers. The exponential is bounded below by the sixteenth repeated squaring of $[1+v'/65536]_+$ for a lower exponent $v'$. The two reported parts are individually floored, while the combined numerator is floored once after summing.

## Replay

~~~sh
python3 -B gain.py 2 72 44 24
python3 -B gain.py 3 72 44 24
python3 -B gain.py 3 24 18 12 --simple
python3 -B gain_arb.py 72 44 24
~~~

Compare the first two records with gain2.json and gain3.json. The smaller check is an alternative bound. The last line uses a separate interval implementation. See the checks in [the proof map](README.md) for a second angular integration, signed tangencies and deliberate failure cases. All these estimates concern the same extra term and may never be added together.
