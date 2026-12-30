# A disjoint 3D pair increment

Use **only** with the archived spatial pair calculation whose events 1 and 2 require $|w|\ge1+a(r-b)$. Its extra angular band is already included in the replacement planar calculation. Do not add a band to that planar result. This band also avoids the new active-third strip because event 2 here requires $U<1+a(1-r)$.

Retain the $d=3$ parameters, normalizations and finite tests in SPATIAL.md. Take the two insertions of events 1 and 2 but restrict $w$ to
$$
1\le |w|<D_{\rm act}=1+a(r_{\rm act}-b_{\rm act}).
$$
They both pass the revised tests toward $e,w$. Both endpoints have a first-step replacement, so the test toward $w$ permits at least $|w|-r_{\rm act}/2\ge(1+x)/2$. The nearest point $e$ still fails the original test and determines its partner uniquely. The original spatial event 0 instead requires $e$ to pass. In event 1 we use the more restrictive companion condition of PAIRS.md at the first outsider, sufficient for $Z<J(L,r)$. Event 2 is unchanged except for the orientation of $w$. Thus the added band uses only inactive pairs.

Keep the upper and lower bounds on the insertion radii denoted by capital and lower-case letters respectively, as in SPATIAL.md. Take the original $x,z,\eta$ parameterization. Orient $w$ about $e$ relative to the tag. The polar cosine is uniform on $[-1,1]$. Its upper threshold for $|w|\ge 1$ is $r_{\rm act}/2$. Its lower threshold for $|w|<D_{\rm act}$ is $(1+r_{\rm act}^2-D_{\rm act}^2)/(2r_{\rm act})$. Both thresholds lie in range since $D_{\rm act}-1\le B(1-a)=0.08$ while $r_{\rm act}\ge1-B/a>0.57$. The band fraction is $(D_{\rm act}^2-1)/(4r_{\rm act})$.

An upper bound on the separation at $e$ is $A(1,r,D)$ with $D=1+X\min(Z,1-a)\eta_{\rm hi}$, using the upper layer $X$ and upper endpoint $Z$ of the $z$ box. The threshold cosine increases in pair length at fixed $D\ge1$. At $w$, use separation $G(1,r,1)$, and at the tag use $G(1,1,R)$. On either first-outsider sphere in event 1, use the common upper exclusion widths $G(1,l,1+y)$ and $\arccos(r/(2L))$ with the corresponding separation bound. In event 2 use the two upper widths $G(1,l,1+y)$ with the separation bound at the tag. Apply the two-cap estimate of PAIRS.md. The witness occupation, candidate bounds, sweep and Jensen scores from PAIRS.md still apply with $|w|\ge1$. In particular, conditional on the fixed locations, witness and candidate tests apply to the residual process. They do not require $w$ to pass the old test.

The band factor times the radial square becomes $r_{\rm act}(D_{\rm act}^2-1)/4$. Within one layer and $z$ box, write $b=1-X/a$, $q=x\min(z,1-a)$ and $\Delta=\min(1-X,l_{\rm aux})-b$, where $l_{\rm aux}=1-X(1-z)/a$. Both $r_{\rm act}\ge b+\Delta\eta$ and $D_{\rm act}\ge1+q\eta$ hold. The code integrates the lower cubic
$$
(b+\Delta\eta)(2q\eta+q^2\eta^2)/4
$$
exactly on each $\eta$ bin. The remaining factors are the old Jacobian, the lower second radial square and the factor 28 from the two ordered insertions. The bounded-local argument of SPATIAL.md is unchanged.

## Replay

Run from this directory. Replace the final argument with the directory containing the pinned `pairs.py` as appropriate.

~~~sh
python3 -B band.py .
python3 -B band_float.py
~~~

With python-flint 0.9.0, the first command verifies the source digest and computes at 96 bits. The two integers are 687569331794 and 227556675170 at denominator $10^{17}$. Their sum is $915126006964/10^{17}$ in layer units. Multiplication by $m_3>0.27698013918254510235$ gives an extra $0.00000253471728778$ after flooring in cost units. The second program uses NumPy and the independent area formulas of check_pairs.py, with a two-point Gauss rule for the cubic. Its deviations from the directed floors are below $10^{-17}$ in layer units. This is a numerical cross-check of transcription only.
