"""Finite numerical diagnostics for the revised triple price, not a proof.

Run with Python 3.10+ and the standard library only. Integer coordinates
make the inputs reproducible. Square roots and costs use decimal arithmetic
with a tolerance for rounding. The matching oracle enumerates every possible
partner of the first remaining point and memoizes the residual subset.
"""

import json
from decimal import Decimal as D
from decimal import localcontext
from functools import lru_cache
from itertools import combinations
from random import Random

SEED = 113_1668
CASES = 128
PRECISION = 70
EPS = D("1e-49")


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def distances(points):
    require(len(points) % 2 == 0 and len(points) >= 4, "invalid cloud size")
    require(len(set(points)) == len(points), "repeated point")
    return [
        [D(sum((u - v) ** 2 for u, v in zip(x, y))).sqrt() for y in points]
        for x in points
    ]


def optimum(dist):
    @lru_cache(None)
    def cost(mask):
        if not mask:
            return D(0)
        first = mask & -mask
        rest = mask ^ first
        i = first.bit_length() - 1
        return min(
            dist[i][j] + cost(rest ^ (1 << j))
            for j in range(i + 1, len(dist))
            if rest & (1 << j)
        )

    return cost((1 << len(dist)) - 1)


def sl3(dist):
    vertices = range(len(dist))
    owner = [None] * len(dist)
    triples = []
    for group in combinations(vertices, 3):
        middle = sorted(dist[i][j] for i, j in combinations(group, 2))[1]
        outside = [j for j in vertices if j not in group]
        nearest = {i: min(dist[i][j] for j in outside) for i in group}
        if middle < min(nearest.values()):
            for i in group:
                require(owner[i] is None, "overlapping triples")
                owner[i] = group
            triples.append((group, outside, nearest))
    return owner, triples


def prices(dist, triples, a, cap):
    vertices = range(len(dist))
    r = [min(d for j, d in enumerate(row) if i != j) for i, row in enumerate(dist)]
    h = [min(dist[i][j] - a * r[j] for j in vertices if j != i) for i in vertices]
    y = [min(cap * r[i], (a * r[i] + h[i]) / 2) for i in vertices]

    def phi(i, radius):
        one = max((1 - cap) * radius, ((1 - a) * radius + a * r[i]) / 2)
        return min(radius / 2, one)

    old, new, unguarded = {}, {}, {}
    for group, outside, nearest in triples:
        old[group] = max(D(0), min(phi(i, nearest[i]) - y[i] for i in group))
        new[group] = max(
            D(0),
            min(
                min(dist[i][j] / 2, dist[i][j] - y[j]) - y[i]
                for i in group
                for j in outside
            ),
        )
        unguarded[group] = max(
            D(0), min(dist[i][j] - y[i] - y[j] for i in group for j in outside)
        )
    return y, old, new, unguarded


def strengthened(dist,triples,y,a,cap):
    val=D(0)
    for group,outside,_ in triples:
        # Relabel by increasing internal edge length. Ties give equally valid choices.
        edges=sorted((dist[i][j],i,j) for i,j in combinations(group,2))
        r,x,i=edges[0]
        middle=edges[1][0]
        z=next(j for j in group if j not in (x,i))
        Y=min(((1+a)*middle-a*r)/2,cap*middle)
        slack=middle-r/2-Y
        guard={j:max(D(0),min(min(dist[j][k]/2,dist[j][k]-y[k])-y[j] for k in outside)) for j in group}
        require(slack>=-EPS and y[z]<=Y+EPS,'internal slack')
        val+=min(guard[z],slack+min(guard[x],guard[i]))
    return val


def edge_violations(dist, owner, y, z):
    failures = 0
    for i, j in combinations(range(len(dist)), 2):
        charge = y[i] + y[j]
        if owner[i] != owner[j]:
            charge += z.get(owner[i], D(0)) + z.get(owner[j], D(0))
        failures += charge > dist[i][j] + EPS
    return failures


def clouds(d):
    def embed(x, y=0, z=0):
        return (x, y, z)[:d]

    yield "two_triples", [embed(x) for x in (0, 1, 3, 13, 15, 16)]
    yield (
        "protected_pair",
        [embed(0), embed(10), embed(5, 9), embed(25), embed(26), embed(70, 20, 7)],
    )
    rng = Random(SEED + d)
    for k in range(CASES):
        n = (8, 10, 12, 14)[k % 4]
        points = []
        while len(points) < n:
            point = tuple(rng.randrange(10001) for _ in range(d))
            if point not in points:
                points.append(point)
        yield "random", points


def audit(d):
    a, cap = (D(".85"), D(".75")) if d == 2 else (D(".75"), D(".66"))
    stats = {
        "dimension": d,
        "seed": SEED + d,
        "random_clouds": 0,
        "constructed_clouds": 0,
        "edges_per_price_rule": 0,
        "matching_optima": 0,
        "sl3_triples": 0,
        "strictly_improved_triples": 0,
        "improved_random_clouds": 0,
    }
    controls = {}
    for case, (kind, points) in enumerate(clouds(d)):
        label = f"d={d} case={case} {kind}"
        dist = distances(points)
        owner, triples = sl3(dist)
        y, old, new, unguarded = prices(dist, triples, a, cap)
        require(all(new[t] + EPS >= old[t] for t in old), f"{label} dominance")
        improved = sum(new[t] > old[t] + EPS for t in old)
        if kind == "random":
            stats["random_clouds"] += 1
            stats["improved_random_clouds"] += int(improved > 0)
        else:
            stats["constructed_clouds"] += 1
            require(improved > 0, f"{label} missing strict gain")
        stats["sl3_triples"] += len(triples)
        stats["strictly_improved_triples"] += improved
        stats["edges_per_price_rule"] += len(dist) * (len(dist) - 1) // 2
        best = optimum(dist)
        improved = strengthened(dist,triples,y,a,cap)
        require(improved+EPS>=sum(new.values()),'improvement reversed')
        require(sum(y)+improved<=best+EPS, 'stronger charge exceeds optimum')
        stats["matching_optima"] += 1
        for rule, z in (("old", old), ("new", new)):
            require(not edge_violations(dist, owner, y, z), f"{label} {rule} edge")
            require(sum(y) + sum(z.values()) <= best + EPS, f"{label} {rule} dual")
        if kind == "two_triples":
            require(len(triples) == 2, "missing two-triple fixture")
            controls["missing_half_guard_violates_edge"] = bool(
                edge_violations(dist, owner, y, unguarded)
            )
            controls["missing_half_guard_exceeds_optimum"] = (
                sum(y) + sum(unguarded.values()) > best + EPS
            )
            controls["zero_price_breaks_dominance"] = any(old[t] > EPS for t in old)
            require(all(controls.values()), "negative control unexpectedly passed")
    require(controls and stats["improved_random_clouds"] > 0, "missing coverage")
    return dict(**stats, negative_controls_detected=controls, passed=True)


def main():
    with localcontext() as ctx:
        ctx.prec = PRECISION
        print(
            json.dumps(
                {
                    "diagnostic_only": True,
                    "decimal_precision": PRECISION,
                    "absolute_tolerance": str(EPS),
                    "results": [audit(2), audit(3)],
                },
                sort_keys=True,
                indent=2,
            )
        )


if __name__ == "__main__":
    main()
