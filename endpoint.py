"""Directed Simpson enclosures for endpoint main and base, Python-FLINT."""

from flint import arb as A, arb_series as S, ctx
import flint

ctx.prec = 96
ctx.cap = 5
PI = A.pi()


def cap(c, d):
    if d == 2:
        return (c.acos() - c * (1 - c * c).sqrt()) / PI
    return (2 - 3 * c + c**3) / 4


def area(s, b, d):
    # b=s-h, 0<=b<1
    h = s - b
    u = b + (1 - b * b) / (2 * s)
    k = 1 - (1 - b * b) / (2 * s * h)
    return h**d * (1 - cap(k, d)) - cap(u, d), u


def integrands(d):
    a, B = (A(17) / 20, A(1) / 2) if d == 2 else (A(7) / 10, A(13) / 50)

    def main(x):
        W = area(1, x / a, d)[0]
        return 1 - (1 + W) ** (-A(d + 1) / d)

    def base(x, t):
        W = area(1, x / a, d)[0]
        s = 1 + x * t / (1 - a)
        V, u = area(s, x * (1 - t) / a, d)
        F = 1 - u.acos() / PI if d == 2 else (1 + u) / 2
        p = -A(2 * d + 1) / d
        return (
            (d + 1) * s ** (d - 1) * F * ((1 + V) ** p - (1 + V + W) ** p) * x / (1 - a)
        )

    return B, main, base


def simpson(n):
    w = A(1) / (6 * n)
    return [
        (A(i) / (2 * n), w * (1 if i in (0, 2 * n) else (4 if i % 2 else 2)))
        for i in range(2 * n + 1)
    ]


def calculate(d, n, m):
    B, main, base = integrands(d)
    f = sum(B * wi * main(B * xi) for xi, wi in simpson(n))
    g = sum(
        B * wi * sum(wj * base(B * xi, tj) for tj, wj in simpson(m))
        for xi, wi in simpson(n)
    )
    ef = eg = A(0)
    xb = B / n
    tb = A(1) / m
    for i in range(n):
        X = A((2 * i + 1) * xb / 2, xb / 2)
        D = S([X, 1])
        ef += abs(main(D)[4]) * xb**4
        for j in range(m):
            T = A((2 * j + 1) * tb / 2, tb / 2)
            eg += abs(base(D, T)[4]) * xb**4 + abs(base(X, S([T, 1]))[4]) * tb**4
    ef *= B / (120 * n)
    eg *= B / (120 * n * m)
    print(
        d,
        n,
        m,
        "main",
        f,
        "err",
        ef.abs_upper(),
        "base",
        g,
        "err",
        eg.abs_upper(),
        flush=True,
    )
    return A(f, ef.abs_upper()), A(g, eg.abs_upper())


if __name__ == "__main__":
    print(flint.__version__)
    for d, lower, upper in [
        (2, "0.157733146", "0.06253597"),
        (3, "0.08670607416", "0.0274385655"),
    ]:
        main, base = calculate(d, 100, 100)
        if not (main > A(lower) and base < A(upper)):
            raise ArithmeticError("Endpoint enclosure failed")
        print(f"PASS d={d} I_main>{lower} I_base<{upper}", flush=True)
