"""Lower sums for disjoint Poisson contacts in dimensions two and three.

Use python-flint 0.9.0. See the accompanying argument for normalization.
"""

import argparse
import json
from flint import arb as A, ctx


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


def sup(a, *other):
    for b in other:
        a = a.max(b)
    return a


def inf(a, *other):
    for b in other:
        a = a.min(b)
    return a


def knots(a, b, count):
    return [a + (b - a) * i / count for i in range(count + 1)]


def compute(d, sizes, Ny):
    Nu, Np, Ns, Nr, Nl, Nx = sizes
    zero, one, pi = A(0), A(1), A.pi()
    half = one / 2
    if d == 2:
        a, c, unit, perim, curv = 17 * one / 20, 3 * one / 4, pi, 2 / pi, 1 / (3 * pi)
    else:
        a, c, unit, perim, curv = (
            3 * one / 4,
            33 * one / 50,
            4 * pi / 3,
            3 * one / 4,
            3 * one / 16,
        )

    def extent(q, b):
        return inf(half * q / (1 - c), b / (1 - a))

    def level(r, u):
        return sup((r - half) / c, (r - one) / a + u)

    def swept(mu, cap, b, core):
        return inf(
            sup(core, inf(cap / 2 + c * mu, b + a * mu)), sup(core, extent(cap, b))
        )

    def cap(t):
        # Radius one, fraction cut off outside a plane at distance t.
        require(t > -1 and t < 1, "flat cap")
        if d == 2:
            return (t.acos() - t * (1 - t * t).sqrt()) / pi
        return half - (3 - t * t) * t / 4

    def outside(r, k):
        # Companion sphere beyond the core.
        t = (r * r - k * k + 1) / (2 * r)
        return k**d * (1 - cap((r - t) / k)) - cap(t)

    def extension(Z, X, dist):
        # Extra volume of the small ball beyond the larger one.
        if dist <= Z - X:
            return zero
        if dist >= Z + X:
            return X**d
        if not (dist > Z - X and dist < Z + X):
            return inf(X**d, perim * X ** (d - 1) * sup(zero, dist + X - Z))
        t = (Z * Z + dist * dist - X * X) / (2 * dist)
        return X**d * cap((t - dist) / X) - Z**d * cap(t / Z)

    def profile(u, U, p, P):
        # Supersets for the two radii are computed without assuming independence.
        cap_lo = sup(u * p, 1 - 2 * U * (1 - p))
        b_lo = sup((1 - a) * u * p, 1 - U * (2 - (2 - a) * p))
        small_lo = sup(u, cap_lo)
        cap_hi = sup(U * P, 1 - 2 * u * (1 - P))
        b_hi = sup((1 - a) * U * P, 1 - u * (2 - (2 - a) * P))
        small_hi = sup(U, cap_hi)
        end = extent(one, one - a * u)
        z0, z1 = sup(U, half / c), extent(one, one - a * U)
        x0, x1 = (
            sup((small_hi - cap_lo / 2) / c, (small_hi - b_lo) / a),
            extent(cap_lo, b_lo),
        )
        ell = knots(u * sup(p, half / c), end, Nl)
        cum, vol, sky = [], [], []
        for v in ell:
            Z = swept(v, one, 1 - a * u, one)
            X = inf(Z, swept(v, cap_hi, b_hi, small_hi))
            H = (
                Z**d
                + extension(Z, X, U)
                + inf(extension(X, X, U * P), extension(Z, X, U * (1 + P)))
            )
            cum.append(sup(H, cum[-1]) if cum else H)
            z = swept(v, one, 1 - a * U, one)
            x = swept(v, cap_lo, b_lo, small_lo)
            q = sup(U, x)
            t = sup(z, q)
            R = sup(q, (t * t - U * U).sqrt())
            # Angle bound for two successive changes of center.
            loss = ((R * R + t * t - U * U) / (2 * R * t)).acos() + 2 * (
                U * P / (2 * q)
            ).asin()
            V = v**d * (half - loss / (2 * pi) + curv * v / Z)
            require(V > 0 and (not vol or V > vol[-1]), "increasing witness volumes")
            vol.append(V)
            sky.append((z, x))
        beta = (P / 2).acos() / pi
        amounts = [(cum[0], zero)]
        for i, (start, h) in enumerate(zip(ell, ell[1:])):
            amount = cum[i + 1] - cum[i]
            z, x = sky[i]
            length = sup(zero, inf(z1, h) - sup(z0, start))
            joined = sup(zero, inf(h, z1, x1) - sup(start, z0, x0))
            large = (z + c * length) ** d - z**d
            small = (x + c * joined) ** d - x**d
            premium = inf(amount, beta * large + (1 - beta) * small)
            amounts.append((premium, sup(vol[i], half * start**d)))
            amounts.append((amount - premium, vol[i]))
        return cum[0], amounts

    def angular(u, U):
        # We keep angular conditions coupled to the same radial cell for both
        # inequalities. Each s cell has a single common bound on the earlier mass.
        mesh = knots(one, extent(one, one - a * U), Ns)
        for s, t in zip(mesh, mesh[1:]):
            Y, Z = s**d - 1, t**d - 1
            area = (Z - Y) * (Z + Y) / (2 * Nr)
            kl, kh = level(s, u), level(t, U)
            lo, hi = kl / s, kh / t
            eta = (u / (2 * t)).asin()
            ca = []
            for j in range(Nr):
                i, jj = j, j + 1
                r, R = (1 + Y * j / Nr).root(d), (1 + Z * (j + 1) / Nr).root(d)
                low, high = (1 + Z * i / Nr).root(d) / t, (1 + Y * jj / Nr).root(d) / s

                def cosine(b, q):
                    return (1 + b * b - q * q) / (2 * b)

                near = sup(cosine(low, lo), cosine(high, lo))
                far = cosine(inf(high, sup(low**2, 1 - hi * hi).sqrt()), hi)
                require(
                    near < 1 and far < 1 and near > -1 and far > -1, "contact angles"
                )
                theta, alpha = near.acos(), far.acos()
                k = level(r, u)
                yaw = 2 * (U / (2 * r)).asin() / pi
                h = k**d * (half - yaw + curv * k / r)
                boost = curv * k / (r * d)
                e = sup(h, k**d * (half + boost))
                gap = sup(zero, theta - eta)
                if d == 2:
                    freq = theta / pi
                    penalty = gap * gap / (4 * pi * theta)
                    mean = theta / 2
                else:
                    freq = (1 - near) / 2
                    mean = (theta.sin() - near * theta) / (1 - near)
                    penalty = (theta.sin() - inf(theta, eta).sin() - gap * near) / (
                        4 * pi * freq
                    )
                extra = penalty + (2 * eta - mean) / (2 * pi)
                phi = 2 * (k / (2 * r)).asin()
                ca.append((R, e, h, freq, penalty, extra, alpha, phi))
            ang = sum(v[3] for v in ca) / Nr
            fmax = outside(one, hi) / hi**d
            floor = fmax * kh**d
            reach = inf(ang * Z, kh**d - floor) / 2
            cutoff = inf(*[v[6] for v in ca])
            maxmark = sup(*[v[1] for v in ca])
            for R, e, h, freq, penalty, extra, alpha, phi in ca:
                bad = zero
                if d == 2:
                    earlier = half + (eta - (cutoff + phi) / 2) / pi
                    bad = (
                        outside(t, kh) + outside(R, level(R, U)) + earlier * (R**d - 1)
                    )
                yield (
                    area,
                    freq,
                    penalty,
                    extra,
                    alpha,
                    2 * eta,
                    e,
                    h,
                    bad,
                    floor,
                    reach,
                    maxmark,
                )

    nu = 4 + one / d
    knots_x = [A(2) ** (one * j / Nx) for j in range(-5 * Nx, 5 * Nx + 1)]

    def intensity(lo, hi):
        # Exact mass and barycenter for x^nu dx.
        def moment(j):
            return (hi ** (nu + j) - lo ** (nu + j)) / (nu + j)

        total = moment(1)
        return moment(2) / total, total

    def factors(rows, lo, hi):
        m, scale = intensity(lo, hi)
        p0 = p1 = p2 = p3 = zero
        parts = []
        for (
            mass,
            cprob,
            loss,
            extra,
            alpha,
            eta2,
            e,
            h,
            bad,
            floor,
            reach,
            maxmark,
        ) in rows:
            G = floor + reach * (1 - (-hi * maxmark).exp())
            pref = mass * cprob * (-m * G).exp() / m

            def term(mark):
                ratio = (-m * mark).exp()
                v = pref * (1 - ratio)
                return v, pref * mark * ratio - v * (1 / m + G)

            v1, d1 = term(e)
            v2, d2 = term(h)
            p0 += v1
            p1 += d1
            p2 += extra * v2 - loss * v1
            p3 += extra * d2 - loss * d1
            if d == 2:
                off = eta2 - alpha
                w = mass * (-m * bad).exp() / (4 * pi**2 * m)
                parts.append((w, bad + 1 / m, (off * off, 2 * off, one)))
        far = (
            [
                [
                    sum(v * (-t if deriv else 1) * a[j] for v, t, a in parts)
                    for j in range(3)
                ]
                for deriv in (0, 1)
            ]
            if d == 2
            else None
        )
        return m, scale, p0, p1, p2, p3, far

    def angle_mean(rho, steps=24):
        span = pi - (rho / 2).acos()
        theta = []
        for k in range(1, steps + 1):
            c = -(k * span / steps).cos() if d == 2 else (1 + rho / 2) * k / steps - 1
            theta.append(((1 - rho * c) / (1 + rho**2 - 2 * rho * c).sqrt()).acos())
        return half - sum(theta) / (2 * pi * steps)

    def sector(u, U, p, P):
        """Second, disjoint test region at y. Costs exclude core and sweep."""
        # In a common radial test shell, both thresholds equal the auxiliary ones.
        P0 = 1 - 2 * U * (1 - p)
        P1 = 1 - 2 * u * (1 - P)
        F0 = 1 - U * (2 - (2 - a) * p)
        F1 = 1 - u * (2 - (2 - a) * P)
        T = sup(U, P1)
        C = sup(u, P0)
        By = extent(P0, F0)
        delta = (2 - a) * (1 - p)
        near = []
        far = []
        if not Ny or not (By > T and delta < 1):
            return near, far

        def low(s):
            return sup((s - P1 / 2) / c, (s - F1) / a)

        def high(s):
            return sup((s - P0 / 2) / c, (s - F0) / a)

        def opening(tx, tz, alpha):
            # Lower arc length or 2*pi times lower spherical area.
            if not (tx < 1 and tz < 1):
                return zero
            if d == 2:
                X, Z = tx.acos(), tz.acos()
                return sup(zero, inf(2 * X, 2 * Z, X + Z - alpha))
            require(tx <= 0 and alpha < pi / 2, "ordered axis")
            if tz < 0:
                return pi - alpha - 2 * sup(tx, tz).asin()
            t = sup(zero, tz)
            return sup(pi * (1 - t) / 2, pi - alpha - pi * t)

        def guard(r, t):
            return sup(
                (1 - u * u - r * r) / (2 * u * r),
                delta - (1 - delta * delta) * u / (2 * t),
            )

        def cprob(w, theta):
            # Near angular frequencies.
            if d == 2:
                return theta * sup(zero, w - theta / 2) / (2 * pi * pi)
            return sup(
                zero,
                (w * (1 - theta.cos()) - theta.sin() + theta * theta.cos()) / (4 * pi),
            )

        def pack_far(row):
            total = sum(w for w, x in row)
            if total > 0:
                far.append((total, sum(w * x for w, x in row) / total))

        delta_y = (p / 2).acos()
        radial = knots(T, By, Ny)
        yrows = list(zip(radial, radial[1:]))
        for j, (s, t) in enumerate(yrows):
            theta = 2 * (low(s) / (2 * s)).asin()
            q = high(t) / t
            fmax = outside(one, q) / q**d
            K = high(t) ** d
            view = fmax * K
            ctheta = theta / pi if d == 2 else (1 - theta.cos()) / 2
            G = view + inf(K - view, ctheta * (t**d - T**d)) / 2
            near1 = near2 = zero
            old = []
            for i, (r, R) in enumerate(yrows[: j + 1]):
                mass = (R**d - r**d) * (t**d - s**d) / (2 if i == j else 1)
                w = opening(-p * u / (2 * t), guard(r, t), delta_y)
                e = opening(zero, sup((1 - r) / u, delta), delta_y)
                require(e <= w or (e - w).contains(zero), "smaller arc")
                Y = low(r)
                h = Y**d * (
                    half
                    - 2 * (U / (2 * r)).asin() / pi
                    + curv * Y / sup(one, r + delta * U)
                )
                hE = sup(h, half * Y**d)
                require(h > 0, "witness floor")
                win = mass * cprob(w, theta)
                top = mass * cprob(e, theta)
                near1 += win * h + top * (hE - h)
                near2 += win * h * h + top * (hE * hE - h * h)
                if d == 2:
                    alpha = sup((r / (2 * t)) ** 2, 1 - q * q).sqrt().acos()
                    freq = sup(zero, w - alpha) / (2 * pi)
                    J = C**2 * (
                        outside(R / C, high(R) / C) + outside(t / C, high(t) / C)
                    )
                    old.append((mass * freq * freq, J + 2 * (R**2 - T**2) / 3))
            if near1 > 0:
                hm = near2 / near1
                require(hm > 0, "first weight")
                near.append((near1 / hm, G, hm))
            pack_far(old)

        if d == 2:
            delta_z = 2 * (P / 2).asin()
            outer = knots(one, extent(one, 1 - a * U), Ny)
            for s, t in zip(outer, outer[1:]):
                old = []
                kz = level(t, U)
                for r, R in yrows:
                    ky = high(R)
                    chi = sup(zero, (sup(ky, kz) - u) / (r + s))
                    wy = opening(-p * u / (2 * R), sup(guard(r, R), chi), delta_y)
                    wz = opening(zero, chi, delta_z)
                    mass = (R**2 - r**2) * (t**2 - s**2) * wy * wz / (4 * pi * pi)
                    J = C**2 * outside(R / C, ky / C) + outside(t, kz)
                    old.append((mass, J + 2 * (R**2 - T**2 + t**2 - 1) / 3))
                pack_far(old)
        return near, far

    def sector_factors(m, near, far):
        V = V1 = F = F1 = zero
        for amt, G, h in near:
            t = amt * (-m * G).exp() / m
            z = (-m * h).exp()
            b = t * (1 - z)
            V += b
            V1 += t * h * z - b * (1 / m + G)
        for amt, G in far:
            f = amt * (-m * G).exp() / m
            F += f
            F1 -= f * (1 / m + G)
        return V, V1, F, F1

    def integral(u, U, p, P, data):
        arc = 2 * (P / 2).acos()
        b = arc / (2 * pi)
        avg = sup(b, angle_mean(P))
        C, pieces = profile(u, U, p, P)
        near, extra_far = sector(u, U, p, P)

        def cost(y):
            return sum(w * (-y * j).exp() for w, j in pieces)

        ordered = combined = zero
        L = cost(knots_x[0])
        for lo, hi, (m, scale, p0, p1, p2, p3, far) in zip(knots_x, knots_x[1:], data):
            H = cost(hi)
            slope = (H - L) / (hi - lo)
            B = L + slope * (m - lo)
            L = H
            e = (-m * B).exp()
            add, add_slope, D, D1 = sector_factors(m, near, extra_far)
            # Keep all powers of the contact saving. In the plane the
            # multiplier uses the minimum angular fraction, leaving
            # both lower functions affine in that fraction.
            h = lo**3
            z = h * ((avg if d == 3 else b) * p0 + p2 + add)
            require(z > 0, "positive contact exponent")
            multiplier = z.expm1() / z
            ez = z.exp()
            if d == 2:
                zp = h * (b * p1 + p3 + add_slope)
                deriv = (ez - multiplier) * zp / z
                ep = e * (deriv - multiplier * (B + m * slope))
            e = e * multiplier
            ordered += scale * e * (avg * p0 + p2 + add)
            if d == 3:
                continue
            core = (-m * C).exp()

            def joint(phase):
                v = e * (phase * p0 + p2 + add)
                v_slope = e * (phase * p1 + p3 + add_slope) + ep * (
                    phase * p0 + p2 + add
                )
                # Tangent to each far angular square at b.
                length = 2 * pi * phase
                coeff = (one, length, arc * (2 * length - arc))
                w = core * (sum(x * y for x, y in zip(coeff, far[0])) + D)
                w_slope = (
                    core * (sum(x * y for x, y in zip(coeff, far[1])) + D1) - w * C
                )
                require(
                    v > 0 and w > 0,
                    ("contact mass", d, u, U, p, P, m, v, w, e, C, lo, hi),
                )

                # Split near the kinks of the two tangents. Any ordered
                # subdivision is valid, including the empty one.
                def line(x):
                    return inf(v + (x - m) * v_slope, w + (x - m) * w_slope)

                cuts = {0, 2**16}
                for gap, rate in (
                    (v - w, v_slope - w_slope),
                    (v, v_slope),
                    (w, w_slope),
                ):
                    if rate.contains(0):
                        continue
                    cut = (m - gap / rate - lo) / (hi - lo)
                    if 0 < cut < 1:
                        cuts.add(int((cut.mid() * 2**16).floor().unique_fmpz()))
                points = [lo + (hi - lo) * index / 2**16 for index in sorted(cuts)]
                total = zero
                for x, y in zip(points, points[1:]):
                    require(x < y, "ordered nodes")
                    center, mass = intensity(x, y)
                    chord = ((y - center) * line(x) + (center - x) * line(y)) / (y - x)
                    total += mass * sup(zero, chord)
                return total / scale

            base = joint(b)
            gain = sup(zero, joint(half) - base)
            combined += scale * (base + gain * (avg - b) / (half - b))
        return ordered, combined

    wall = (1 - (1 - a) / (2 - 2 * c)) / a
    zones = [one / 64, one / 8, half, half / c, wall, one]
    n = 0
    net = both = zero
    for j, (low, high) in enumerate(zip(zones, zones[1:])):
        grid = knots(low, high, Nu)
        for i, (u, U) in enumerate(zip(grid, grid[1:])):
            if j == 4 and i + 1 == Nu:
                continue
            hull = list(angular(u, U))
            xs = [factors(hull, start, h) for start, h in zip(knots_x, knots_x[1:])]
            edge = zero if j < 3 else sup(zero, 1 - (1 / U - 1) / a)
            rho = knots(edge, one, Np)
            for p, P in zip(rho, rho[1:]):
                admissible = half + ((p / 2).asin() / pi if d == 2 else p / 4)
                weight = (
                    admissible
                    * (P**d - p**d)
                    * (U ** (2 * d) - u ** (2 * d))
                    / (4 * d * unit.root(d))
                )
                a0, b0 = integral(u, U, p, P, xs)
                net += weight * a0
                both += weight * b0
                n += 1
    return n, net, both


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prec", type=int, default=128)
    p.add_argument(
        "--grid",
        type=int,
        nargs=6,
        default=(17, 20, 24, 6, 24, 4),
        metavar=("U", "RHO", "S", "R", "LEVEL", "INTENSITY"),
    )
    p.add_argument(
        "--y",
        type=int,
        default=10,
        help="y radial bins. Use zero for the z-only control.",
    )
    p.add_argument("--d", type=int, choices=(2, 3))
    args = p.parse_args()
    require(args.prec >= 80 and min(args.grid) >= 1 and args.y >= 0, "arguments")
    ctx.prec = args.prec
    for dim in [args.d] if args.d else [2, 3]:
        n, v, w = compute(dim, args.grid, args.y)

        def below(x):
            return int((x * 10**17).floor().unique_fmpz())

        print(
            json.dumps(
                dict(
                    d=dim,
                    boxes=n,
                    prec=args.prec,
                    grid=args.grid,
                    y=args.y,
                    ordered=str(v),
                    joint=str(w) if dim == 2 else None,
                    floors=[below(v), below(w) if dim == 2 else None],
                )
            ),
            flush=True,
        )
