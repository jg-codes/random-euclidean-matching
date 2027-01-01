"""Directed shell sum for odd components of sizes 5, 7 and 9.

Requires python-flint 0.9.0. All inputs are fixed here. Standard
output includes one integer ledger per dimension and component size.
"""

from fractions import Fraction as Q
from functools import lru_cache
import json
from math import comb, factorial
from flint import arb, ctx

ctx.prec = 152
PI = arb.pi()
GEOM = 64
ANGLE = 80
STEPS = 48
MESH = 200
DEN = 10**23
RATES = (6, 8, 10, 12, 14, 16, 18)
CAP = {2: Q(3, 4), 3: Q(33, 50)}


def real(q):
    return arb(q.numerator) / q.denominator


def upper_min(values):
    return min(x.upper() for x in values)


def units(x):
    if not (x.is_finite() and x >= 0):
        raise ArithmeticError(f"unresolved lower endpoint {x}")
    return int((DEN * x).lower().floor().unique_fmpz())


def ball_cap(d, x):
    if d == 2:
        return (x.acos() - x * (1 - x**2).sqrt()) / PI
    return (2 + x) * (1 - x) ** 2 / 4


def sphere_cap(d, x):
    return x.acos() / PI if d == 2 else (1 - x) / 2


@lru_cache(None)
def far(d, z, width):
    """Fraction beyond width from a point at radius z, ball then sphere."""
    if width >= 1 + z:
        return arb(0), arb(0)
    a = real((1 + z**2 - width**2) / (2 * z))
    b = real((width**2 + z**2 - 1) / (2 * z * width))
    return (
        1 - ball_cap(d, a) - real(width) ** d * ball_cap(d, b),
        sphere_cap(d, -a),
    )


def success(d, k, a):
    if a >= 1:
        return arb(1)
    p = far(d, Q(1), 2 * a)[0]
    fail = p ** (k - 2) * (k - 1 - (k - 2) * p)
    for i in range(1, GEOM + 1):
        p, q = far(d, Q(i, GEOM), 2 * a)
        term = p ** (k - 2) + (k - 2) * (1 - p) * q * p ** (k - 3)
        mass = arb(i**d - (i - 1) ** d) / GEOM**d
        fail += (k - 1) * term * mass
    return max(arb(0), (1 - fail).lower())


def roots(d, k, b, good):
    width = b / CAP[d]
    if width >= 2:
        return arb(k + 1)
    p = far(d, Q(1), width)[0]
    other = (1 - p) ** (k - 1)
    for i in range(GEOM):
        p, q = far(d, Q(i, GEOM), width)
        mass = arb((i + 1) ** d - i**d) / GEOM**d
        other += (k - 1) * mass * (1 - q) * (1 - p) ** (k - 2)
    return upper_min((arb(k + 1), 1 + other / good))


@lru_cache(None)
def directions(d, k):
    for_h = []
    for i in range(ANGLE):
        h = arb(i) / ANGLE
        s = sphere_cap(d, h)
        b = ball_cap(d, h)
        for_h.append((k * s, 1 - (1 - s) * (1 - b) ** (k - 1)))
    return for_h


def coefficients(d, k, good):
    moments = [arb(1)] + [arb(0)] * d
    for i, (cap, chance) in enumerate(directions(d, k)):
        p = upper_min((arb(1), cap, chance / good))
        for j in range(1, d + 1):
            moments[j] += p * ((i + 1) ** j - i**j) / ANGLE**j
    return [comb(d, j) * z for j, z in enumerate(moments)]


def witness(d, x, b):
    k = (x - b) / real(CAP[d])
    if d == 2:
        area = arb(1) / 2 - (1 / x).asin() / PI + k / (3 * PI * x)
    else:
        area = arb(1) / 2 - 1 / (2 * x) + 3 * k * (1 - 1 / x**2).sqrt() / (16 * x)
    if not (area > 0):
        raise ArithmeticError("nonpositive cone")
    return k**d * area


def integral(d, k, b, good):
    poly = coefficients(d, k, good)

    def volume(x):
        return sum(poly[j] * x ** (d - j) for j in range(d + 1))

    beta = k + arb(1) / d
    x = real(2 * b)
    step = (real(b / (1 - CAP[d])) - x) / STEPS
    core = volume(x)
    pieces = []
    for _ in range(STEPS):
        pieces.append((witness(d, x, real(b)), volume(x + step) - volume(x)))
        x += step
    best = arb(0)
    for r in RATES:
        h = core * r / 10
        bound = core + sum((h / (h + w)) ** (beta + 1) * m for w, m in pieces)
        score = (beta * (1 - bound / h)).exp() / h**beta
        best = max(best, score.lower())
    return best


def component(d, k):
    beta = k + arb(1) / d
    unit = PI if d == 2 else 4 * PI / 3
    scale = beta.gamma() / factorial(k - 1) / unit.root(d)
    terms = []
    for i in range(int(CAP[d] * MESH), 3 * MESH):
        a = Q(i, MESH)
        b = Q(i + 1, MESH)
        good = success(d, k, a)
        if good == 0:
            terms.append(0)
            continue
        nroots = roots(d, k, b, good)
        lower = scale * good / nroots / MESH * integral(d, k, b, good)
        terms.append(units(lower))
    margin = 1 - CAP[d]
    simple = margin / (d * k * (k + 1)) * (1 + 1 / margin) ** (-d * k)
    return dict(
        sites=k + 1,
        first=int(CAP[d] * MESH),
        terms=terms,
        total=sum(terms),
        empty_annulus=units(scale * real(simple)),
    )


def main():
    report = dict(
        precision=ctx.prec,
        denominator=DEN,
        mesh=MESH,
        radial=GEOM,
        directions=ANGLE,
        sweep=STEPS,
        rates=RATES,
        results={},
    )
    for d in (2, 3):
        data = [component(d, k) for k in (4, 6, 8)]
        report["results"][str(d)] = dict(rows=data, total=sum(r["total"] for r in data))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
