"""Rebuild every directed term independently, including the empty-annulus control.

The second formula uses the two-circle lens and the sphere-sphere intersection
polynomial, the distribution of a rounded support, and differences of sweep
weights. No imports from the production file.
"""

from functools import lru_cache
import json
from pathlib import Path
from flint import arb as R, ctx

ctx.prec = 220
pi = R.pi()
ROOT = Path(__file__).resolve().parent
UNIT = 10**23


def demand(ok, msg):
    if not ok:
        raise ValueError(msg)


@lru_cache(None)
def coverage(d, i, rad, num, den):
    # Fractions CLOSE to a leaf, volume then surface.
    if num * rad >= den * (rad + i):
        return R(1), R(1)
    z = R(i) / rad
    t = R(num) / den
    A = z * z + 1 - t * t
    if d == 2:
        cross = ((1 + t + z) * (1 + t - z) * (t + z - 1) * (z + 1 - t)).sqrt()
        theta = R.atan2(cross, A)
        phi = R.atan2(cross, 2 * z * z - A)
        return (theta + t * t * phi - cross / 2) / pi, theta / pi
    volume = (1 + t - z) ** 2 * (z * z + 2 * z * (1 + t) - 3 * (1 - t) ** 2) / (16 * z)
    return volume, (2 * z - A) / (4 * z)


def at_most_one(p, n):
    return (1 - p) ** n + n * p * (1 - p) ** (n - 1)


def shape(d, k, a, cap, rad):
    if a >= 200:
        return R(1)
    sp = coverage(d, rad, rad, a, 100)[0]
    chance = 1 - at_most_one(sp, k - 1)
    for i in range(rad):
        p, q = coverage(d, i + 1, rad, a, 100)
        bad = (1 - q) * at_most_one(p, k - 2) + q * (1 - p) ** (k - 2)
        chance -= bad * (k - 1) * ((i + 1) ** d - i**d) / rad**d
    return max(R(0), chance.lower())


def multiplicity(d, k, b, cap, rad, g):
    expected = coverage(d, rad, rad, b, cap)[0] ** (k - 1)
    for j in range(rad - 1, -1, -1):
        p, q = coverage(d, j, rad, b, cap)
        expected += p ** (k - 2) * q * (k - 1) * ((j + 1) ** d - j**d) / rad**d
    return min(R(k + 1), (1 + expected / g).upper())


def volume_polynomial(d, k, g):
    count = 80
    tail = [min(R(1), ((1 - R(1) / 2**k) / g).upper())]
    for i in range(1, count):
        h = R(i) / count
        if d == 2:
            y = (1 - h * h).sqrt()
            p = R.atan2(y, h) / pi
            q = p - h * y / pi
        else:
            p = (1 - h) / 2
            q = (2 - 3 * h + h**3) / 4
        tail.append(
            min(R(1), (k * p).upper(), ((1 - (1 - p) * (1 - q) ** (k - 1)) / g).upper())
        )
    tail.append(R(0))
    moments = []
    for j in range(1, d + 1):
        moments.append(
            sum(
                (left - r) * (i + 1) ** j
                for i, (left, r) in enumerate(zip(tail, tail[1:]))
            )
            / count**j
        )
    if d == 2:
        return lambda x: x * x + 2 * moments[0] * x + moments[1]
    return lambda x: x**3 + 3 * x * (x * moments[0] + moments[1]) + moments[2]


def score(d, k, b, cap, g):
    V = volume_polynomial(d, k, g)
    grid = [
        (2 * R(b) / 200 * (48 - j) + R(b) / (200 - cap) * j) / 48 for j in range(49)
    ]
    B = list(map(V, grid))
    W = []
    for x in grid[:-1]:
        t = (200 * x - b) / cap
        if d == 2:
            W.append(t * t * ((1 / x).acos() + t / (3 * x)) / pi)
        else:
            W.append(
                t**3 * ((x - 1) / (2 * x) + 3 * t * (x * x - 1).sqrt() / (16 * x * x))
            )
    best = R(0)
    for r in range(3, 10):
        rate = B[0] * r / 5
        w = [R(1)]
        for volume in W:
            v = 1 / (1 + volume / rate)
            w.append(v ** (k + 1) * v.root(d))
        w.append(R(0))
        mean = sum(s * (left - z) for s, left, z in zip(B, w, w[1:]))
        value = ((1 - mean / rate - rate.log()) * (k + R(1) / d)).exp()
        best = max(best, value.lower())
    return best


def base(d, k):
    val = R(1) / 2 if d == 2 else (R(4) / 3).gamma() * (3 / (4 * pi)).root(3)
    for j in range(1, k):
        val *= 1 + R(1) / (j * d)
    return val


def rebuild(d, k):
    cap = 150 if d == 2 else 132
    scale = base(d, k)
    terms = []
    for a in range(cap, 600):
        g = shape(d, k, a, cap, 64)
        if g == 0:
            terms.append(0)
            continue
        multiplicity_upper = multiplicity(d, k, a + 1, cap, 64, g)
        value = score(d, k, a + 1, cap, g) * g / multiplicity_upper * scale / 200
        demand(value > 0, "invalid term")
        terms.append(int((UNIT * value).lower().floor().unique_fmpz()))
    return terms


def compare(gold, trial):
    demand(len(gold) == len(trial), "changed term count")
    for idx, (u, v) in enumerate(zip(gold, trial)):
        demand(type(v) is int and v == u, f"mismatch at term {idx}: {u} vs {v}")


def main():
    data = json.loads((ROOT / "certificate.json").read_text())
    demand(
        {k: v for k, v in data.items() if k != "results"}
        == {
            "precision": 152,
            "denominator": 10**23,
            "mesh": 200,
            "radial": 64,
            "directions": 80,
            "sweep": 48,
            "rates": list(range(6, 19, 2)),
        },
        "header",
    )
    output = {}
    for d in (2, 3):
        sample = data["results"][str(d)]
        demand([r["sites"] for r in sample["rows"]] == [5, 7, 9], "sites")
        n = 0
        total = 0
        for row in sample["rows"]:
            k = row["sites"] - 1
            terms = rebuild(d, k)
            compare(terms, row["terms"])
            demand(row["first"] == (150 if d == 2 else 132), "offset")
            demand(sum(terms) == row["total"], "row sum")
            gamma = R(1) / 4 if d == 2 else R(17) / 50
            annulus = (
                base(d, k)
                * gamma
                * (gamma / (1 + gamma)) ** (d * k)
                / (d * k * (k + 1))
            )
            delta = UNIT * annulus - row["empty_annulus"]
            demand(
                delta > -R(1) / 10**20 and delta < 1 + R(1) / 10**20, "empty annulus"
            )
            n += len(terms)
            total += sum(terms)
        demand(total == sample["total"], "dimension sum")
        output[str(d)] = dict(total=total, matched=n)
    changed = terms.copy()
    changed[-1] += 1
    changed[-2] -= 1
    try:
        compare(terms, changed)
    except ValueError:
        output["preserved_sum_mutation"] = "rejected"
    else:
        raise ArithmeticError("undetected tampering")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
