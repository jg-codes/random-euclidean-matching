"""Small rational checks used in the directed triple estimate."""
from fractions import Fraction as Q
from math import factorial


def require(x):
    if not x:
        raise ArithmeticError("constant enclosure failed")


def atan(k):
    # Alternating arctangent series, 20 terms plus next positive term.
    lo = sum(Q((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(20))
    return lo, lo + Q(1,41*k**41)


a,b = atan(5)
c,d = atan(239)
# Machin identity. tan(4 atan(1/5)) = 120/119. The difference
# with atan(1/239) lies in (0,pi/2) and has tangent 1.
require((Q(120,119)-Q(1,239))/(1+Q(120,119)*Q(1,239)) == 1)
pi0,pi1 = Q(3141592653589793,10**15), Q(3141592653589794,10**15)
require(pi0 < 16*a-4*d < 16*b-4*c < pi1)
require(pi1**34 / factorial(34) < Q(1,2**44))
N = 2048
H = sum(Q(1,j) for j in range(1,N+1))
log2 = sum(Q(2,(2*j+1)*3**(2*j+1)) for j in range(12))
require(1 - H + 11*log2 + Q(1,2*(N+1)) > Q(422784,10**6))
require(Q(56418958,10**8)**2 * pi1 < 1)
require(Q(62035049,10**8)**3 * 4*pi1/3 < 1)
print("PASS pi, cosine series remainder, mean log lower bound and both normalizations")
