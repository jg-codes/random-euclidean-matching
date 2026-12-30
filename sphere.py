"""Directed rectangular lower sum for the extra pair term in 3D."""

import flint
from flint import arb as A, ctx
from endpoint import area
from radius import mean_turn

ctx.prec = 96


def pair(n):
    a, B = A(7) / 10, A(13) / 50
    dx = B / n
    dr = dx / (1 - a)
    p = -A(10) / 3
    total = A(0)
    for i in range(1, n):
        x1 = i * dx
        x2 = (i + 1) * dx
        b1 = 1 - x1 / a
        b2 = 1 - x2 / a
        W = area(1, x2 / a, 3)[0]
        turn = mean_turn(3,b1,W)
        F = 1 - 3 * b2 * b2 / 8
        rows = []
        for j in range(i):
            r1, r2 = 1 + j * dr, 1 + (j + 1) * dr
            w = x1 / a - (r2 - 1) * (1 - a) / a
            V, U = area(r2, w, 3)
            tau = (1 - U) / 2
            s2 = (r1 * r1 + r1 * r2 + r2 * r2) / 3
            # diagonal rectangle weight is exactly half by symmetry of r^2 s^2
            left = s2 * (1 - tau - (1 - U * U).sqrt() * turn).max(0)
            right = s2 * (1 - 2 * tau - (1 - U * U).sqrt() * turn).max(0)
            rows.append((left, right, V, (r2**3 - 1) * F))
            for k, (L, _, V0, C) in enumerate(rows):
                Q = 1 + V + V0 + C
                total += L * right * (Q**p - (Q + W) ** p) / (2 if j == k else 1)
    return 28 * dx * dr**2 * total


if __name__ == "__main__":
    print(flint.__version__)
    n = 320
    lower = "0.002923575415540485"
    value = pair(n)
    print(n, value, flush=True)
    if not value > A(lower):
        raise ArithmeticError("Pair enclosure failed")
    print(f"PASS I_repeat>{lower}", flush=True)
