"""Directed rectangular lower sum for the extra pair term in 2D."""

import flint
from flint import arb as A, ctx
from endpoint import area
from radius import mean_turn

ctx.prec = 96


def pair(n, m):
    a, B = A(17) / 20, A(1) / 2
    dx = B / n
    p = -A(7) / 2
    total = A(0)
    for i in range(1, n):
        x1 = i * dx
        x2 = (i + 1) * dx
        b1 = 1 - x1 / a
        b2 = 1 - x2 / a
        W = area(1, x2 / a, 2)[0]
        turn = mean_turn(2,b1,W)
        F = 1 - 2 * (1 - b2 * b2 / 2).acos() / A.pi()
        rows = []
        for j in range(m):
            r1, r2 = [1 + x1 / (1 - a) * A(k) ** 2 / (m * m) for k in (j, j + 1)]
            w = x1 / a - (r2 - 1) * (1 - a) / a
            V, U = area(r2, w, 2)
            v = w * (2 * r2 - w)
            if not (v < 1):
                U = v.sqrt() / r2
            tau = U.acos() / A.pi()
            s2 = (r2 * r2 - r1 * r1) / 2
            rows.append((s2, tau, V, (r2**2 - 1) * F))
            for k, (L, T, V0, C) in enumerate(rows):
                Q = 1 + V + V0 + C
                angular = (1 - T / 2 - tau - turn).max(0) ** 2
                factor = L * s2 * angular / (2 if j == k else 1)
                total += factor * (Q**p - (Q + W) ** p)
    return 15 * dx * total


if __name__ == "__main__":
    print(flint.__version__)
    n, m = 270, 180
    lower = "0.007319449672898948"
    value = pair(n, m)
    print(n, m, value, flush=True)
    if not value > A(lower):
        raise ArithmeticError("Pair enclosure failed")
    print(f"PASS I_repeat>{lower}", flush=True)
