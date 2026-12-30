"""Arithmetic support for the odd-triple integral. Standard Python."""
from math import isqrt, factorial
from bisect import bisect_right
from fractions import Fraction as Q

U=10**8
PL,PH=314159265,314159266
A_STEP=10000
def need(test):
    if not test: raise ArithmeticError("arithmetic guard")
def constants():
    def atan(k):
        lo=sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(10))
        return lo,lo+Q(1,21*k**21)
    a,b=atan(5)
    c,e=atan(239)
    need(Q(PL,U)<16*a-4*e<16*b-4*c<Q(PH,U))
    low=sum(Q(11,5)**(3*i+1)*Q((-1)**i,(3*i+1)*factorial(i)) for i in range(60))
    need((2*low)**3>Q(11079,10000)**3*Q(4*PH,3*U))
def angles():
    # An upper bound for -cos on a grid, using the degree-18 Taylor lower bound.
    f=factorial(18)
    coeff=[(-1)**i*(f//factorial(2*i))*U**(18-2*i) for i in range(10)]
    out=[]
    for a in range(0,PL+1,A_STEP):
        c=0
        for k in reversed(coeff):
            c=c*a*a+k
        out.append(-(c//(f*U**17)))
    need(out==sorted(out))
    return out
TABLE=angles()
def acoslo(c):
    if c>=U: return 0
    return (bisect_right(TABLE,-c)-1)*A_STEP
def cap(c):
    # Normalized circular segment of height 1-c.
    if c>=U: return 0
    if c<=-U:return U
    b=isqrt(U*U-c*c)+(c>0)
    return max(0,(acoslo(c)*U-c*b)//PH)
def ceil(a,b):
    return -((-a)//b)
def overlap(x,z,s,d):
    # Downward rounded normalized two-ball intersection.
    if s>=x+z: return 0
    if s<=abs(x-z):return min(x,z)**d//U**(d-1)
    if d==2:
        c=ceil((s*s+x*x-z*z)*U,2*s*x)
        k=ceil((s*s+z*z-x*x)*U,2*s*z)
        return (x*x*cap(c)+z*z*cap(k))//U**2
    return (x+z-s)**2*(s*s+2*s*(x+z)-3*(x-z)**2)//(16*s*U**2)
def cubert(n):
    if not n:return 0
    x=1<<((n.bit_length()+2)//3)
    while True:
        y=(2*x+n//(x*x))//3
        if y>=x:return x
        x=y
def grid(spec,factor):
    for left,right,n in spec:
        n*=factor
        a=left*(U//1000)
        for i in range(1,n+1):
            b=left*(U//1000)+(right-left)*(U//1000)*i//n
            yield a,b
            a=b
