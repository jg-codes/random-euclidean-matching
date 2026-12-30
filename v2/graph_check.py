"""Finite tests for the ordered Poisson argument, using exact event probabilities."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod

def check(n=5):
    pairs=list(combinations(range(n),2))
    probs=[1,4,2,3,1]
    samples=[(mask,prod(p if mask&(1<<i) else 5-p for i,p in enumerate(probs))) for mask in range(1<<n)]
    tests=0
    strict=0
    for enc in range(1<<len(pairs)):
        edges=[0]*n
        for bit,(i,j) in enumerate(pairs):
            if enc&(1<<bit):
                edges[i]|=1<<j
                edges[j]|=1<<i
        # The first q occupied vertices are subject to requirements in the sense
        # that among indices 0,...,q-1 every occupied one needs a witness.
        P=Q(1)
        for q in range(1,n+1):
            v=q-1
            P*=1-Q(probs[v],5)*prod(Q(5-probs[j],5) for j in range(q,n) if edges[v]&(1<<j))
            true=Q(sum(weight for mask,weight in samples if all(not mask&(1<<i) or mask&edges[i] for i in range(q))),5**n)
            if P>true:raise ArithmeticError((enc,q,P,true))
            strict+=P<true
            tests+=1
    # If vertex 0 can use vertex 1 but not conversely, the same product can fail.
    # Both require a neighbor. Only the empty graph of occupied points succeeds.
    truth=Q(1,4)
    bad_product=(1-Q(1,2)*Q(1,2))*(1-Q(1,2))
    if not bad_product>truth:raise ArithmeticError('negative control')
    print('PASS',tests,'ordered graph and prefix combinations,',strict,'strict inequalities')
    print('Negative control with an asymmetric witness relation:',bad_product,'>',truth)
if __name__=='__main__':check()
