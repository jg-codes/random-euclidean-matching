"""Finite audit in integer arithmetic for the 113a compatibility lemma.

The proof is in GUARD.md. Costs, prices and rooms are represented in fortieths
of a distance unit. No interval or floating-point decisions enter this test.
"""
from functools import lru_cache
from itertools import combinations
from math import isqrt
from random import Random
import argparse
import json


def require(cond: bool, message: str) -> None:
    if not cond:
        raise ArithmeticError(message)


def optimal(d: list[list[int]]) -> int:
    @lru_cache(None)
    def opt(mask: int) -> int:
        if not mask:
            return 0
        i = (mask & -mask).bit_length() - 1
        tail = mask ^ (1 << i)
        return min(d[i][j] + opt(tail ^ (1 << j))
                   for j in range(len(d)) if tail & (1 << j))
    return 40 * opt((1 << len(d)) - 1)


def audit(d: list[list[int]], unsafe: bool = False) -> dict[str, int | list[int]]:
    n = len(d)
    require(n >= 4 and n % 2 == 0, "need an even set of at least four points")
    points = range(n)
    require(len({d[i][j] for i, j in combinations(points, 2)}) == n * (n-1) // 2, "ties")
    nn = [min((j for j in points if j != i), key=d[i].__getitem__) for i in points]
    h = [d[i][j] for i, j in enumerate(nn)]
    ordinary = [[17*h[i] + 20*d[i][j] - 17*h[j] for j in points] for i in points]
    first = [row.copy() for row in ordinary]
    active: list[tuple[int, int, int, int, int]] = []
    for i, j in enumerate(nn):
        if i >= j or nn[j] != i:
            continue
        r = d[i][j]
        L, z, x, y = min((d[a][k], k, a, b) for k in points if k not in (i, j)
                         for a, b in ((i, j), (j, i)))
        Z = min(d[z][k] for k in points if k not in (x, y, z))
        Y = min(30*L, 37*L-17*r)
        if 20*Z >= Y:
            active.append((x, y, z, Y, Z))
        for q in points:
            if q in (i, j):
                continue
            if 20*Z < Y or (Z < 2*L-r and (unsafe or q == z)):
                for w in (i, j):
                    first[q][w] = 40*d[q][w]-20*r
                    require(first[q][w] >= ordinary[q][w], "replacement fell")
            elif Z < 2*L-r:
                # The two reservations of equation (C), in fortieths.
                for w in (i, j):
                    reserve = min(40*d[q][w]-20*r,40*d[q][z]-20*Z)
                    first[q][w] = max(ordinary[q][w], reserve)
    require(len({i for x,y,z,_,_ in active for i in (x,y,z)}) == 3*len(active), "overlap")
    marked = [[nn[i] == j or nn[j] == i for j in points] for i in points]
    F = [min([30*h[i]] + [first[i][j] for j in points if marked[i][j]]) for i in points]
    p = [min([F[i]] + [max(first[i][j], min(20*d[i][j],40*d[i][j]-F[j]))
        for j in points if i != j and not marked[i][j]]) for i in points]
    require(all(p[i] + p[j] <= 40*d[i][j] for i,j in combinations(points,2)), "edge payment")
    u = p.copy()
    credits: list[int] = []
    cross = dropped = tight = 0
    for x, y, z, Y, Z in active:
        r = d[x][y]
        require(p[x] == p[y] == 20*r, "mutual price")
        s, sp = 40*d[x][z]-20*r-Y, 40*d[y][z]-20*r-Y
        out = [q for q in points if q not in (x,y,z)]
        room: list[int] = []
        for q in out:
            B = min(30*h[q], *(ordinary[q][i] for i in (x,y,z)))
            if p[q] > B:
                cross += 1
            for i, base in ((z,Y),(x,20*r-sp),(y,20*r-s)):
                room.append(min(20*d[q][i],40*d[q][i]-B)-base)
        charge = max(0,min(room))
        credits.append(charge)
        u[z] = min(Y,p[z])+max(0,p[z]-20*Z)
        if p[z] > 20*Z:
            dropped += 1
            require(u[z]+charge <= p[z], "drop")
        elif charge and not unsafe:
            for q in out:
                for i, req in ((z,Y+charge),(x,20*r+max(0,charge-sp)),(y,20*r+max(0,charge-s))):
                    slack = min(20*d[q][i], 40*d[q][i]-p[q])-req
                    require(slack >= 0, "outside guard")
                    tight += int(slack == 0)
    total = sum(u) + sum(credits)
    opt = optimal(d)
    if not unsafe:
        require(total <= opt, "matching cost exceeded")
    return dict(total=total,opt=opt,price=p,accounted=u,credits=credits,
                cross=cross,dropped=dropped,tight=tight,active=len(active))


def negative_control() -> dict[str,dict[str,int | list[int]]]:
    # x=0, y=-200, z=250, |xq|=253, |zq|=299. The only irrational
    # distance |yq| lies in (365,366) and never binds, see GUARD.md.
    def instance(length: int) -> list[list[int]]:
        return [[0,200,250,253],[200,0,450,length],[250,450,0,299],[253,length,299,0]]
    out = {}
    for mode in (False,True):
        a,b = (audit(instance(m),mode) for m in (365,366))
        require(a == b, "endpoint mismatch")
        if mode:
            require(int(str(a["total"])) > int(str(a["opt"])), "failed to detect overcount")
        else:
            require((a["total"],a["opt"]) == (19960,19960), "planar witness")
        out["unsafe" if mode else "guarded"] = a
    return out


def spatial_control() -> dict[str,int]:
    # The control has a positive definite Gram matrix. Use the same
    # a=17/20 and c=3/4 to test the finite argument in a second dimension.
    d=[[0,20,40,41],[20,0,50,55],[40,50,0,59],[41,55,59,0]]
    g=[[d[i][0]**2+d[j][0]**2-d[i][j]**2 for i in range(1,4)] for j in range(1,4)]
    det=sum(g[0][i]*(g[1][(i+1)%3]*g[2][(i+2)%3]-g[1][(i+2)%3]*g[2][(i+1)%3]) for i in range(3))
    require(g[0][0]>0 and g[0][0]*g[1][1]>g[0][1]**2 and det==4693784800,"Gram determinant")
    good=audit(d,False)
    bad=audit(d,True)
    require((bad['total'],bad['opt'],good['total'])==(3177,3160,3160),'spatial control')
    return dict(doubled_gram_det=det,unsafe=3177,opt=3160,guarded=3160)


def stress(tries: int,seed: int) -> dict[str,int]:
    require(tries > 0, "empty test")
    rnd = Random(seed)
    sums = dict(checked=0,ties=0,active=0,cross=0,dropped=0,tight=0)
    for k in range(tries):
        n = 4+2*(k%4)
        dim = 1+(k//4)%4
        pts = [[rnd.randrange(10000000) for _ in range(dim)] for _ in range(n)]
        d = [[0]*n for _ in range(n)]
        for i,j in combinations(range(n),2):
            ds = sum((a-b)**2 for a,b in zip(pts[i],pts[j]))
            d[i][j] = d[j][i] = 1+isqrt(ds-1) if ds else 0
        edges = {d[i][j] for i,j in combinations(range(n),2)}
        if 0 in edges or len(edges) < n*(n-1)//2:
            sums["ties"] += 1
            continue
        result = audit(d)
        sums["checked"] += 1
        for key in ("active","cross","dropped","tight"):
            sums[key] += int(str(result[key]))
    require(sums["checked"] > 0, "no nondegenerate cases")
    return sums


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, default=4000)
    parser.add_argument("--seed",type=int,default=20261231)
    opts=parser.parse_args()
    print(json.dumps(dict(control=negative_control(),spatial=spatial_control(),config=vars(opts),audit=stress(opts.trials,opts.seed)),indent=2))
