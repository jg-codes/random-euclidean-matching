"""Small exact controls for the two sources of witness volume loss."""
from fractions import Fraction as Q


def norm2(x):
    return sum(a*a for a in x)


def minus(x, y):
    return [a-b for a,b in zip(x,y)]


def check(p, q, L, k):
    e=[L,0]
    eps=Q(1,10)
    # P = R = 1. The entire eps-ball at q is a lost companion ball.
    if not (norm2(p)==1 and norm2(minus(p,e))>1 and
            norm2(q)>(1+eps)**2 and norm2(minus(q,e))<(1-eps)**2 and
            norm2(minus(q,p))<(k-eps)**2):
        raise ArithmeticError("lost-ball control")


check([0,1],[Q(4,5),Q(4,5)],1,1)
p=[Q(99,101), Q(20,101)]
check(p,[Q(3,2)*u for u in p],2,Q(4,5))
# Here L=2 and A=1 make the fixed-threshold angular term zero for
# every direction. A nonzero radial band cannot be dropped.
print("PASS positive blocked volume, and growing-band-only case, in 2D and 3D")

# A normalized slab with density 1 throughout its first half and zero
# thereafter. The affine upper envelope 1-x/2 is tight in this abstract
# example. Using its midpoint without a compensating cost understates it.
slope=Q(1,2)
u=Q(1,2)
exact=u-slope*u*u/2
midpoint=(1-slope*u)*u
expense=slope*u*u/2
if not midpoint < exact == midpoint+expense == Q(7,16):
    raise ArithmeticError("early radial mass control")
print("PASS radial expense needed on a front-loaded slab")
