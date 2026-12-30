"""Directed lower sums for the original SL3 triple price. Standard Python."""
from math import isqrt, factorial
from bisect import bisect_right
from fractions import Fraction as Q
import json

U=10**8
PL,PH=314159265,314159266
SHELLS=40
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
def radii(s,t,d):
    # s,t are upper endpoints scaled by U.
    a,b=(85,50) if d==2 else (70,26)
    y=min((100+a)*s-a*U,(100+b)*s)
    def radius(m,h):
        m+=200*t
        return max(s,ceil(m,100),min(ceil(m,100-b),ceil(m-a*h,100-a)))
    return radius(100*U,U),radius(y,s)
def grid(spec,factor):
    for left,right,n in spec:
        n*=factor
        a=left*(U//1000)
        for i in range(1,n+1):
            b=left*(U//1000)+(right-left)*(U//1000)*i//n
            yield a,b
            a=b
def run(d,factor=2):
    ss=list(grid([(1000,1300,160),(1300,1900,120),(1900,3500,100),(3500,8000,60)],factor))
    tt=list(grid([(0,30,160),(30,95,140),(95,250,110),(250,700,80),(700,1700,40),(1700,5000,30)],factor))
    total=0
    for low,s in ss:
        theta_lo=acoslo(ceil(U*U,2*low))
        theta_hi=PH-acoslo(-(U*U//(2*s))) # pi - acos(-c), c lower
        if d==2:
            weight=3*(PL-theta_hi)*(s*s-low*low)
            div=4*PH*U**2
        else:
            weight=11079*(4*(s**3-low**3)+3*U*(s*s-low*low))
            div=120000*U**3
        inner=0
        for t0,t in tt:
            x,z=radii(s,t,d)
            A=ceil(2*x**d+z**d,U**(d-1))-overlap(x,x,U,d)-overlap(x,z,s,d)
            M=0
            # Radial shells for the omitted intersection term.
            r=x
            c0=U*U//(2*s)
            bound=isqrt(U*(U+2*c0)//3)
            for i in range(SHELLS):
                R=r+U//SHELLS
                c1=ceil((R*R+U*U-x*x),2*R)
                c2=max(ceil((R*R+s*s-z*z)*U,2*R*s),ceil((R*R+low*low-z*z)*U,2*R*low))
                if d==2:
                    alpha,beta=acoslo(c1),acoslo(c2)
                    v=alpha+beta-theta_hi
                    if v<=0:break
                    g=v*v-max(0,abs(alpha-beta)-theta_hi)**2
                    M+=(R*R-r*r)*g
                else:
                    if c2>=bound:break
                    g=max((U-c1)*(c0-max(c2,-U)),
                          max(0,bound-c1)*(bound-max(0,c2))//3)
                    M+=(R**3-r**3)*g
                r=R
            if d==2:
                A-=M//(U*4*PH*(PH-theta_lo))
                v=isqrt(U**7//A**5)
            else:
                A-=M//(2*U**3*(U+c0))
                v=cubert(U**10//A**7)
            need(A>=U)
            inner+=v*(t-t0)
        total+=weight*inner//div
    return {'dimension':d,'cells':len(ss)*len(tt),'shells':SHELLS,
            'lower_numerator':total,'denominator':U**2}
if __name__=="__main__":
    constants()
    for d in (2,3): print(json.dumps(run(d)),flush=True)
