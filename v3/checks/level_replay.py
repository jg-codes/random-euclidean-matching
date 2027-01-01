"""Floating cross-check of the refined contacts calculation.

NumPy evaluation using the cap and higher powers of the gain, with
moment differences at interior subdivisions. The formulas share the
same proof. Floating-point comparisons are diagnostic only.
"""

import os
from math import fsum, pi, asin, acos

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"
import numpy as np  # noqa: E402


def second(d, u, U, p, P, n, m, C, H, Hp):
    # Disjoint y contacts on the very same triple layer.
    a, c = (0.85, 0.75) if d == 2 else (0.75, 0.66)
    plo = 1 - 2 * U * (1 - p)
    phi = 1 - 2 * u * (1 - P)
    flo = 1 - U * (2 - (2 - a) * p)
    fhi = 1 - u * (2 - (2 - a) * P)
    B = min(plo / (2 - 2 * c), flo / (1 - a))
    T = max(U, phi)
    clo = max(u, plo)
    delta = (2 - a) * (1 - p)
    if B-T <= 32*np.spacing(max(abs(T),abs(B),1.0)) or delta >= 1 or not n:
        return [0.0 * m] * 6

    def k(r, lat=False):
        if lat:
            return np.maximum((r - 0.5 * plo) / c, (r - flo) / a)
        return np.maximum((r - 0.5 * phi) / c, (r - fhi) / a)

    grid = np.linspace(T, B, n + 1)
    i, j = np.triu_indices(n)
    r = grid[i]
    R = grid[i + 1]
    s = grid[j]
    t = grid[j + 1]
    mass = (R**d - r**d) * (t**d - s**d) / (1 + (i == j).astype(int))
    theta = 2 * np.arcsin(k(s) / (2 * s))
    alpha = np.arccos(np.maximum(r / (2 * t), np.sqrt(np.maximum(0, (1 - (k(t, True) / t) ** 2)))))
    def guard(r,t):
        # If the unit core is tangent to the angular locus, a spurious
        # floating crescent of width sqrt(epsilon) can alter an integer floor.
        part=(1-u)-r
        part=np.where(np.abs(part)<=32*np.spacing(1.0),0,part)
        return np.maximum(1+part*(1+u+r)/(2*u*r),delta+(delta*delta-1)*u/(2*t))
    cond=guard(r,t)
    xcond = -p * u / (2 * t)
    elev = np.maximum((1 - r) / u, delta)
    # half-angle x and z, geodesic intersection.
    alpha0 = acos(p / 2)
    if d == 2:

        def arc(tx, tz):
            X = np.arccos(np.clip(tx, -1, 1))
            Z = np.arccos(np.clip(tz, -1, 1))
            return np.maximum(0, np.minimum(np.minimum(2 * X, 2 * Z), X + Z - alpha0))
    else:

        def arc(tx, tz):
            halfsphere = pi - alpha0
            larger = np.minimum(-np.arcsin(np.clip(np.maximum(tx, tz), -1, 1)), pi / 2)
            cond = np.clip(tz, 0, 1)
            return np.maximum(
                0,
                np.where(
                    tz > 0,
                    np.maximum((1 - cond) * pi / 2, halfsphere - pi * cond),
                    halfsphere + 2 * larger,
                ),
            )

    w = arc(xcond, cond)
    w2 = arc(0, elev)
    angle = np.maximum(0, w - alpha)
    if d == 2:

        def close(w):
            return np.maximum(0, w - theta / 2) * theta / (2 * pi * pi)

        far = (angle / (2 * pi)) ** 2
    else:

        def close(w):
            return np.maximum(
                0, w * (1 - np.cos(theta)) - np.sin(theta) + theta * np.cos(theta)
            ) / (4 * pi)

        far = np.where(w > alpha, (angle * np.cos(alpha) + np.sin(alpha) - np.sin(w)) / (4 * pi), 0)
    near = close(w)
    out = close(w2)
    if not (np.min(near - out) > -1e-14):
        raise ArithmeticError("invariant failed")

    def exterior(q, k):
        # Distance q, core radius clo
        A = (q * q + clo * clo - k * k) / (2 * q * clo)
        L = (q * q + k * k - clo * clo) / (2 * q * k)

        def cap(z):
            z = np.clip(z, -1, 1)
            if d == 2:
                return (np.arccos(z) - z * np.sqrt(1 - z * z)) / pi
            return 0.5 - 0.75 * z + 0.25 * z**3

        return k**d * (1 - cap(L)) - clo**d * cap(A)

    J = exterior(R, k(R, True)) + exterior(t, k(t, True)) + 2 / 3 * (R**d - T**d)
    h2 = k(r) ** d / 2
    h = k(r) ** d * (
        0.5
        - 2 * np.arcsin(U / (2 * r)) / pi
        + (1 / (3 * pi) if d == 2 else 3 / 16) * k(r) / np.maximum(1, r + U * delta)
    )
    h2 = np.maximum(h2, h)
    y = m[:, None]

    # Regroup the radial intervals as first and second moments of the marked mass.
    def gather(w):
        return np.bincount(j, weights=w, minlength=n)

    def weightedmean(w, v):
        total = gather(w)
        mean = np.divide(gather(w * v), total, out=np.ones(n), where=total > 0)
        return total, mean

    def aggregate(w, v):
        total, mean = weightedmean(w, v)
        z = total * np.exp(-y * (C + mean)) / y
        return z, -z * (C + mean + 1 / y)

    hm = gather(mass * (h * (near - out) + h2 * out))
    hm2 = gather(mass * (h * h * (near - out) + h2 * h2 * out))
    he = np.divide(hm2, hm, out=np.ones(n), where=hm > 0)
    w = hm / he
    a1 = grid[:-1]
    a2 = grid[1:]
    angles = 2 * np.arcsin(k(a1) / (2 * a1))
    cap = angles / pi if d == 2 else (1 - np.cos(angles)) / 2
    V = clo
    clo = 1
    K = k(a2, True)
    R0 = a2
    e = exterior(np.ones_like(a2), K / R0) * a2**d
    G = e + np.minimum(K**d - e, cap * (a2**d - T**d)) / 2
    clo = V
    e0 = np.exp(-y * (G + H[:, None])) / y
    mark = -np.expm1(-y * he)
    uv = w * e0 * mark
    ud = -(H + m * Hp + 1 / m)[:, None] * uv - uv * G + e0 * (1 - mark) * he * w
    wv, wd = aggregate(far * mass, J)
    # Cross-sector separated pairs
    Z = min(1 / (2 - 2 * c), (1 - a * U) / (1 - a))
    grid2 = np.linspace(1, Z, n + 1)
    i, j = [x.ravel() for x in np.indices((n, n))]
    r = grid[i]
    R = grid[i + 1]
    s = grid2[j]
    t = grid2[j + 1]
    mass = (R**d - r**d) * (t**d - s**d)
    k2 = np.maximum((t - 0.5) / c, (t - 1) / a + U)
    chi = np.maximum(0, (np.maximum(k(R, True), k2) - u) / (r + s))
    cond=guard(r,R)
    xcond = -p * u / (2 * R)
    bw = arc(xcond, np.maximum(chi, cond))
    zh = np.arccos(np.minimum(1, chi))
    zh = np.maximum(0, np.minimum(zh + pi / 2 - 2 * asin(P / 2), 2 * zh))
    if d == 3:
        zh = 0 * zh
    X = exterior(R, k(R, True))
    clo = 1
    J = X + exterior(t, k2) + 2 / 3 * ((R**d - T**d) + (t**d - 1))
    cw = bw * zh / (4 * pi * pi)
    cv, cd = aggregate(cw * mass, J)
    return [v.sum(axis=1) for v in (uv, ud, wv, wd, cv, cd)]


def repeat(d, grid, ns2):
    a, c, volume, curvature = (
        (0.85, 0.75, pi, 1 / (3 * pi)) if d == 2 else (0.75, 0.66, 4 * pi / 3, 3 / 16)
    )
    nu = 4 + 1 / d
    na, ntheta, ns, nr, nk, nx = grid

    def outside(length, size):
        alpha = np.arccos((1 + length**2 - size**2) / (2 * length))
        beta = np.arccos((length**2 + size**2 - 1) / (2 * length * size))

        def fraction(t):
            if d == 2:
                return (2 * t - np.sin(2 * t)) / (2 * pi)
            z = np.cos(t)
            return (2 - 3 * z + z**3) / 4

        return size**d - fraction(alpha) - size**d * fraction(beta)

    breaks = (1 / 64, 1 / 8, 1 / 2, 1 / (2 * c), (1 + a - 2 * c) / (2 * a * (1 - c)), 1.0)
    thresholds = np.exp2(np.arange(-5 * nx, 5 * nx + 1) / nx)
    left = thresholds[:-1]
    right = thresholds[1:]

    def swept(ul, uh, rl, rh):
        # Independent endpoint extrema by enumeration over u and rho.
        cases = np.array([(u, rho) for u in (ul, uh) for rho in (rl, rh)])
        u, r = cases.T
        P = np.maximum(u * r, 1 - 2 * u * (1 - r))
        coeff = P - a * u * r
        # Branch-wise lower extrema, because a max of linear terms can
        # attain its minimum between endpoints.
        P = np.append(P, max(min(u*r),min(1-2*u*(1-r))))
        coeff = np.append(coeff, max(min((1-a)*u*r),min(1-u*(2-(2-a)*r))))
        start = ul * max(rl, 1 / (2 * c))
        end = min(1 / (2 - 2 * c), (1 - a * ul) / (1 - a))
        k = np.linspace(start, end, nk + 1)

        def family(bound, q, b, unit):
            low = max(bound(q), unit)
            hi = max(low, min(bound(q) / (2 - 2 * c), bound(b) / (1 - a)))
            return np.clip(np.minimum(bound(q) / 2 + c * k, bound(b) + a * k), low, hi)

        x0 = family(min, P, coeff, ul)
        x1 = family(max, P, coeff, uh)
        z0 = family(min, np.ones_like(u), 1 - a * u, 1)
        z1 = family(max, np.ones_like(u), 1 - a * u, 1)

        x1 = np.minimum(x1,z1)
        def reach(t, Z):
            # Two ordinary cap segments. Containment has zero extension.
            g = np.maximum(0,t-Z+x1)
            alpha=np.arccos(np.clip((t*t+Z*Z-x1*x1)/(2*t*Z),-1,1))
            beta=np.arccos(np.clip((t*t+x1*x1-Z*Z)/(2*t*x1),-1,1))
            def seg(a):
                if d==2:return (a-np.sin(a)*np.cos(a))/pi
                return (1-np.cos(a))**2*(2+np.cos(a))/4
            add=x1**d*(1-seg(beta))-Z**d*seg(alpha)
            return np.where(g<=1e-14,0,np.maximum(0,add))

        top = z1**d + reach(uh, z1) + np.minimum(reach(uh * rh, x1), reach(uh * (1 + rh), z1))
        top = np.maximum.accumulate(top)
        radius = np.maximum(x0 / uh, 1)
        high = z0 / uh
        a1 = 2 * np.arcsin(rh / (2 * radius))
        a2 = np.where(
            high**2 >= radius**2 + 1,
            np.arcsin(1 / high),
            np.arccos(np.clip((high**2 + radius**2 - 1) / (2 * radius * high), -1, 1)),
        )
        v = k**d * (0.5 - (a1 + a2) / (2 * pi) + curvature * k / z1)
        if not (np.all(np.diff(v) >= -1e-14)):
            raise ArithmeticError("invariant failed")
        if not (np.all(np.diff(top) >= -1e-14)):
            raise ArithmeticError("invariant failed")
        # Summation by parts, coefficients of cumulative volumes.
        weights = np.exp(-np.outer(thresholds, v[:-1]))
        left_co = np.column_stack((np.ones(thresholds.size), weights))
        right_co = np.column_stack((weights, np.zeros(thresholds.size)))
        H = np.sum((left_co - right_co) * top, axis=1)
        va = np.maximum(0.5 * k[:-1] ** d, v[:-1])
        zstart = max(uh, 0.5 / c)
        zend = min(1 / (2 - 2 * c), (1 - a * uh) / (1 - a))
        xstart = max((max(max(P), uh) - 0.5 * min(P)) / c, (max(max(P), uh) - min(coeff)) / a)
        xend = min(min(P) / (2 - 2 * c), min(coeff) / (1 - a))

        def active(start, h):
            return np.maximum(0, np.minimum(k[1:], h) - np.maximum(k[:-1], start))

        dz = active(zstart, zend)
        dx = active(max(zstart, xstart), min(zend, xend))
        b0 = acos(rh / 2) / pi
        zpart = (z0[:-1] + c * dz) ** d - z0[:-1] ** d
        xpart = (x0[:-1] + c * dx) ** d - x0[:-1] ** d
        wave = np.minimum(np.diff(top), b0 * zpart + (1 - b0) * xpart)
        H = H - np.sum((weights - np.exp(-np.outer(thresholds, va))) * wave, axis=1)
        return top[0], (H[1:] + H[:-1]) / 2, np.diff(H) / np.diff(thresholds)

    def shells(ul, uh):
        outer = min(1 / (2 - 2 * c), (1 - a * uh) / (1 - a))
        points = np.linspace(1, outer, ns + 1)
        s, t = points[:-1, None], points[1:, None]

        def radius(r, u):
            return np.maximum((r - 0.5) / c, (r - 1) / a + u)

        j = np.arange(nr) / nr
        r = (1 + (s**d - 1) * j) ** (1 / d)
        R = (1 + (t**d - 1) * (j + 1 / nr)) ** (1 / d)
        mass = (t**d - s**d) * ((t**d + s**d) / 2 - 1) / nr
        g = radius(s, ul)
        low = (j + (1 - j) / t**d) ** (1 / d)
        high = (j + 1 / nr + (1 - j - 1 / nr) / s**d) ** (1 / d)

        def cosine(w, k):
            return (w * w + 1 - k * k) / (2 * w)

        theta = np.arccos(np.maximum(cosine(low, g / s), cosine(high, g / s)))
        eta = np.arcsin(ul / (2 * t))
        if d == 2:
            prob = theta / pi
            mean = theta / 2
            loss = np.maximum(0, theta - eta) ** 2 / (4 * pi * theta)
        else:
            prob = np.sin(theta / 2) ** 2

            def phi(x):
                return np.sin(x) - x * np.cos(x)

            mean = phi(theta) / (2 * prob)
            loss = (
                phi(theta)
                - phi(np.minimum(eta, theta))
                - np.minimum(eta, theta) * (np.cos(np.minimum(eta, theta)) - np.cos(theta))
            ) / (4 * pi * prob)
        extra = (2 * eta - mean) / (2 * pi) + loss
        h = radius(t, uh)
        f = outside(1, h / t) / (h / t) ** d
        bmax = (
            np.minimum((1 + f) * h**d, 2 * f * h**d + np.mean(prob, axis=1)[:, None] * (t**d - 1))
            / 2
        )

        far = np.arccos(
            cosine(np.minimum(high, np.sqrt(np.maximum(low**2, 1 - (h / t) ** 2))), h / t)
        )
        radius_low = radius(r, ul)
        v = radius_low**d * (0.5 - 2 * np.arcsin(uh / (2 * r)) / pi + curvature * radius_low / r)
        early = 0.5 + (asin(uh / 2) / pi if d == 2 else uh / 4)
        if d == 2:
            early = (
                0.5 + (eta - far.min(axis=1)[:, None] / 2 - np.arcsin(radius_low / (2 * r))) / pi
            )
        bad = outside(t, h) + outside(R, radius(R, uh)) + early * (R**d - 1)
        edge = np.maximum(v, radius_low**d * (0.5 + curvature * radius_low / r / d))
        return mass, prob, loss, extra, v, edge, bmax, far, eta, bad, f * h**d

    def moment_time(n):
        return (right**n - left**n) / n

    middle = (left + right) / 2
    mass_x = moment_time(nu + 1)
    m = moment_time(nu + 2) / mass_x
    intervals = []
    for i, (start, end) in enumerate(zip(breaks, breaks[1:])):
        steps = np.linspace(start, end, na + 1)
        intervals.extend((i, lo, hi) for lo, hi in zip(steps, steps[1:]))
    values = []
    for part, ul, uh in intervals[:-1]:
        mass, prob, loss, extra, v, edge, G, far, eta, bad, flat = shells(ul, uh)
        z = m[:, None, None]
        # Independent physical tangent via the conditional mean of a
        # truncated exponential on [0,v] for each predecessor.
        hmax = np.max(edge, axis=1)[:, None]
        G = G - (G - flat) * np.exp(-right[:, None, None] * hmax)

        def moment(h):
            out = -np.expm1(-z * h) * np.exp(-z * G)
            moment = (G + 1 / z - h / np.expm1(z * h)) * out
            return out, moment

        ev, ew = moment(edge)
        fv, fw = moment(v)
        bg = np.exp(-z * bad)
        bval, bcost = bg, bad * bg

        start = max(0, 1 - (1 - uh) / (a * uh)) if part >= 3 else 0
        shapes = np.linspace(start, 1, ntheta + 1)
        for rl, rh in zip(shapes, shapes[1:]):
            p = 1 - acos(rl / 2) / pi if d == 2 else (2 + rl) / 4
            weight = (
                p * (rh**d - rl**d) * (uh ** (2 * d) - ul ** (2 * d)) / (4 * d * volume ** (1 / d))
            )
            b = acos(rh / 2) / pi
            tau = np.arange(1, 25) / 24
            if d == 2:
                polar = pi - (pi - acos(rh / 2)) * tau
            else:
                polar = np.arccos(-1 + (1 + rh / 2) * tau)
            actual = np.arctan2(rh * np.sin(polar), 1 - rh * np.cos(polar))
            mean = max(b, 0.5 - np.mean(actual) / (2 * pi))
            C, H, Hp = swept(ul, uh, rl, rh)
            # Absolute contribution, order only.
            H = H + (m - middle) * Hp
            scale = 1 / m * np.exp(-m * H)

            def center(b0):
                return ((ev * (b0 - loss) + fv * extra) * (mass * prob)).sum(axis=(1, 2))

            upper = scale * center(mean)
            U0 = scale * center(b)
            cost = scale * ((ew * (b - loss) + fw * extra) * (mass * prob)).sum(axis=(1, 2))
            U1 = -U0 * (H + m * Hp) - cost

            arc = b * 2 * pi + 2 * eta
            if d == 2:
                farprob = ((arc - far) / (2 * pi)) ** 2
            else:
                # Continuation of the no-wrap formula over lengths past pi.
                farprob = ((arc - far) * np.cos(far) + np.sin(far) - np.sin(arc)) / (4 * pi)
            core = 1 / m * np.exp(-m * C)
            V0 = core * (bval * (mass * farprob)).sum(axis=(1, 2))
            V1 = V0 * (-1 / m - C) - core * (bcost * (mass * farprob)).sum(axis=(1, 2))
            a1, d1, a2, d2, a3, d3 = second(d, ul, uh, rl, rh, ns2, m, C, H, Hp)
            # Undo the already factored common cost for one independent
            # log-gain estimate. Differentiate by the product rule.
            lift=left**3*np.exp(m*H)
            predictor=U0+a1 if d==2 else upper+a1
            z0=lift*predictor
            factor=np.expm1(z0)/z0
            ordered=weight*fsum(mass_x*(a1+upper)*factor)
            if d==3:
                values.append((ordered,0.0))
                continue
            zp=lift*(U1+d1+predictor*(H+m*Hp))
            # Integral of t exp(zt) for t=0..1. Series avoids cancellation
            # in a difference of two nearly equal exponentials.
            diff=np.where(z0<.001,.5+z0*(1/3+z0*(1/8+z0*(1/30+z0/144))),
                           (np.exp(z0)-factor)/z0)
            factor_prime=zp*diff
            def integrate(v0,s0,w,t):
                s=s0*factor+v0*factor_prime
                v=v0*factor
                # Dyadic nodes are always ordered. Width 0 contributes 0.
                def node(q,dq):
                    z=np.divide(q,dq,out=np.zeros_like(q),where=dq!=0)
                    f=np.where(dq==0,0,(m-left-z)/(right-left))
                    return np.floor(np.clip(f,0,1)*65536)/65536
                knots=np.vstack([np.zeros_like(m),node(v-w,s-t),node(v,s),node(w,t),np.ones_like(m)])
                x=left+(right-left)*np.sort(knots,axis=0)
                y=np.minimum(v+s*(x-m),w+t*(x-m))
                u=x[:-1]; h=x[1:]-u
                # Integrate each linear interpolant using endpoint moments.
                # Form differences of powers by expm1 near narrow cells.
                def moment(p):
                    return u**p*np.expm1(p*np.log1p(h/u))/p
                d0,d1=moment(nu+1),moment(nu+2)
                slopes=np.divide(y[1:]-y[:-1],h,out=np.zeros_like(u),where=h>0)
                integrals=d0*y[:-1]+slopes*(d1-u*d0)
                return np.maximum(0,integrals).sum(axis=0)
            b1=.5
            z0=scale*center(b1)
            z1=-z0*(H+m*Hp)-scale*((ew*(b1-loss)+fw*extra)*(mass*prob)).sum(axis=(1,2))
            newprob=farprob+(b1-b)*(arc-far)/pi
            z2=core*(bval*(mass*newprob)).sum(axis=(1,2))
            z3=z2*(-1/m-C)-core*(bcost*(mass*newprob)).sum(axis=(1,2))
            base=integrate(a1+U0,d1+U1,a2+V0+a3,d2+V1+d3)
            peak=integrate(a1+z0,d1+z1,a2+z2+a3,d2+z3+d3)
            joint=weight*fsum(base+(mean-b)/(b1-b)*np.maximum(0,peak-base))
            values.append((ordered,joint))
    return [fsum(v) for v in zip(*values)]


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--grid',nargs=6,type=int,default=[4,5,6,3,7,2])
    parser.add_argument('--y',type=int,default=4)
    args=parser.parse_args()
    for d in (2,3):
        v,w=repeat(d,args.grid,args.y)
        print(d,'grid',args.grid,'y',args.y,'floating',v,w if d==2 else None,
              'floor guesses',int(v*1e17),int(w*1e17) if d==2 else None,flush=True)
