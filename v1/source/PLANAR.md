# A planar replacement for the third-order Bonferroni estimate

This calculation replaces the entire planar repeat term in ENDPOINT.md. Do not add it to the inherited Bonferroni contribution. It uses no inherited bounds on second or third moments.

Keep the same eligible region C, the same count of pairs with p first among all eligible points, the same union L of void regions and the same auxiliary uniform witness z in W as in the spatial proof. Here d=2, a=17/20 and B=1/2. The chord bound for the joint probability of void and witness is unchanged. We give planar bounds on the void volume and the angular measure.

## Void area

Set α=arccos(1−b²/2). At any radii 1≤t≤s≤m, the angular half-width of the exclusion arc on the t circle due to a point at s with exclusion radius h_s is at least α. Indeed the cosine threshold is

$$G(s,t)=\frac{s^2+t^2-h_s^2}{2st}.$$

At fixed s its maximum for t in [1,s] is at an endpoint, by the derivative sign of t²−s²+h_s². At t=1 it is U_s≤U_1 as in the spatial argument, and at t=s it is at most 1−b²/2 since h_s≥bs.

Consequently e,p,q have angular separations at least α. On each circle of radius t between 1 and r the part of C outside the two forbidden discs avoids arcs of half-width α about all three directions. For p and q this follows from the preceding paragraph, and for e it follows from U_t≤U_1. These arcs cover length at least 4α. Indeed the three cyclic gaps are at least α and one must be at least 2α because α≤π/3. Each gap contributes the lesser of its length and 2α. Therefore

$$|L|/\pi\le L_0=V_r+V_s+(r^2-1)(1-2\alpha/\pi).$$

## Angular measure

Define τ_s as the maximum fraction of forbidden directions at radial position s caused by any single point at a radius t≥1,

$$\tau_s=\frac{1}{\pi}\arccos\left(\min_{t\ge1}G(s,t)\right).$$

If v=s²−h_s²≤1 the minimum is U_s. Otherwise it is √v/s. For fixed t the threshold can be written w/t+(t²−w²)/(2st) with w=s−h_s. It decreases with s and increases with x since 0≤w<1≤t, w decreases with s and increases with x. Thus τ increases with radius and decreases with x.

Reflect if necessary so that the auxiliary z lies counterclockwise at angle δ from e. Write D=δ/(2π). Conditional on its radius, δ is uniform on [0,D_t] with D_t≤π b/3 as in the spatial argument. Thus the mean of D is at most b/12.

Measure angular coordinates in turns from e. A sufficient condition for p to avoid e and z is that its angle P lie in [τ_r/2+D,1−τ_r/2], and similarly for q at angle Q with τ_s. To avoid mutual exclusion it suffices to leave a gap of at least τ_s/2 on both sides. For P<Q take

$$\tau_r/2+D\le P\le1-\tau_s,\qquad P+\tau_s/2\le Q\le1-\tau_s/2.$$

These inequalities meet all conditions, including the complementary gap. The area in the unit square is half the squared positive part of 1−τ_r/2−τ_s−D. Reflection of both coordinates about (1+D)/2 gives the same area for Q<P. By convexity in D, averaging over z gives angular fraction at least

$$H(r,s)=[1-\tau_r/2-\tau_s-b/12]_+^2.$$

## Lower sum

Two insertions give 4u²rs dr ds with normalized angular measures. The gamma integral with shape 3/2 supplies a further (3/2)(5/2). Thus with Q=1+L_0,

$$I_{repeat}\ge 15\int_0^B\int_1^m\int_1^s rs H(r,s)[Q^{-7/2}-(Q+W_0)^{-7/2}]\,dr\,ds\,dx.$$

Use equally spaced x intervals. For left endpoint x₁ partition each radial axis by the points 1+x₁(j/M)²/(1−a), j=0,…,M. Use upper radii and lower x for upper bounds on V, τ and b in the angular factor. Use upper x for the lower bounds on W_0 and α. The void factor uses the upper r. As before the inverse power difference decreases in Q and increases in W_0. Integrate rs exactly, halving the weight on the diagonal triangles. The row with x₁=0 has zero radial width and is omitted.

The calculation uses 270 equal x intervals and M=180. The coarse angular estimate above gives 0.00697858416. The reported result in `planar.py` applies the further refinement in ANGLE.md, replacing the bound on the mean angle in the angular factor. Use the refined value only.
