"""Finite tests for the sweep and internal slack argument.

These exact finite tests do not contribute to any numerical certificate.
Uses only Python's standard library.
"""
from functools import lru_cache
from itertools import combinations, product
from math import isqrt, prod
from random import Random

def check(ok):
    if not ok:
        raise ArithmeticError('finite test failed')

def bernoulli(n=4):
    # A finite analogue of (1). At i<j, 2 means mutual permission to
    # serve as a neighbor, 1 means j may use i only, 0 means neither.
    # An external witness flag excuses a point from needing any neighbor.
    den=n+2
    p=list(range(1,n+1))
    pairs=list(combinations(range(n),2))
    masses=[prod(p[i] if m>>i&1 else den-p[i] for i in range(n)) for m in range(1<<n)]
    tests=0
    strict=0
    for flags in product(range(3),repeat=len(pairs)):
        masks=[0]*n
        for (i,j),f in zip(pairs,flags):
            if f>=1:masks[j]|=1<<i
            if f==2:masks[i]|=1<<j
        failures=[sum(1<<i for i in range(n) if m>>i&1 and not (m&masks[i]))
                  for m in range(1<<n)]
        scores=[]
        for i in range(n):
            later=[j for j in range(i+1,n) if masks[i]>>j&1]
            fail=p[i]*prod(den-p[j] for j in later)*den**(n-1-len(later))
            scores.append(den**n-fail)
        for exempt in range(1<<n):
            lhs=sum(w for m,w in enumerate(masses) if not failures[m]&~exempt)
            lhs*=den**(n*n-n)
            rhs=prod(den**n if exempt>>i&1 else scores[i] for i in range(n))
            check(lhs>=rhs)
            strict+=lhs>rhs
            tests+=1
    # Negative control. With two fair sites suppose the first can use
    # the second, but the second cannot use the first. Only the empty
    # sample succeeds. The product bound is then false.
    from fractions import Fraction
    success=Fraction(sum((not present or later) and not later
                         for present,later in product((False,True),repeat=2)),4)
    bad_bound=(1-Fraction(1,2)**2)*(1-Fraction(1,2))
    check(success<bad_bound)
    return tests,strict

def metric(points):
    # Upward rounding preserves the triangle inequality.
    def dist(a,b):
        sq=sum((x-y)**2 for x,y in zip(a,b))*10**12
        return 0 if not sq else 1+isqrt(sq-1)
    return [[dist(p,q) for q in points] for p in points]

def finite(d,a,c,ncases=192):
    rng=Random(34581+d)
    gained=triples=0
    for j in range(ncases):
        n=(6,8,10,12)[j%4]
        V=list(range(n))
        D=metric([tuple(rng.randrange(10**6) for _ in range(d)) for _ in V])
        check(len({D[i][j] for i,j in combinations(V,2)})==n*(n-1)//2)
        r=[min(D[i][j] for j in V if i!=j) for i in V]
        # All prices and the matching objective have scale 200.
        y=[min(2*c*r[i],a*r[i]+min(100*D[i][j]-a*r[j] for j in V if i!=j)) for i in V]
        @lru_cache(None)
        def optimum(mask):
            if not mask:return 0
            i=(mask&-mask).bit_length()-1
            rest=mask^(1<<i)
            return min(200*D[i][j]+optimum(rest^(1<<j)) for j in range(i+1,n) if rest>>j&1)
        cost=sum(y)
        seen=set()
        for T in combinations(V,3):
            edges=sorted(combinations(T,2),key=lambda ij:D[ij[0]][ij[1]])
            x,=set(edges[0])&set(edges[1])
            z,=set(edges[1])-{x}
            w,=set(edges[0])-{x}
            outside=set(V)-set(T)
            R=D[x][z]
            if min(D[i][j] for i in T for j in outside)<=R:continue
            check(not seen.intersection(T))
            seen.update(T)
            Y=min((100+a)*R-a*D[x][w],2*c*R)
            check(y[z]<=Y and y[x]==y[w]==100*D[x][w])
            slack=200*R-y[x]-Y
            G={i:max(0,min(min(100*D[i][j],200*D[i][j]-y[j])-y[i] for j in outside))
               for i in T}
            price=min(G[z],slack+min(G[x],G[w]))
            check(price>=min(G.values()))
            cost+=price
            gained+=price>min(G.values())
            triples+=1
        check(cost<=optimum((1<<n)-1))
    check(gained>0)
    return ncases,triples,gained

if __name__=='__main__':
    print('Bernoulli instances, strict',bernoulli())
    for d,a,c in ((2,85,75),(3,75,66)):
        print(d,'D samples, triples, strict improvements',finite(d,a,c))
