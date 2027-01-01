"""Independent Fraction implementation for a reduced rectangle grid.

Uses the definitions in INTEGRAL.md in physical units. No C++ vectorization,
lookup table, bin ordering or compiled integer scale is reused here.
"""
from fractions import Fraction as F
from itertools import product
from math import ceil, floor
from functools import cache
from bisect import bisect_left,bisect_right
from pathlib import Path
import math
import sys

S=2**17
U=2**36
V=1024
H=F(1,2)


def up(x,s=V):
    return F(ceil(x*s),s)


def down(x,s=S):
    return F(floor(x*s),s)


def addition(d,big,small,separation):
    assert big>=small
    t=separation
    if t+small<=big:return F(0)
    if t>=big+small:return up(small**d)
    h=big-small
    # Deliberately use the expanded BOXES expression rather than the
    # sum of squares in the C++ routine.
    m=(t*t+t*h+h*h-6*h*(big+small)+3*h*(big+small)**2/t)/(12*small**2)
    assert 0<=m<=1
    j=F(100,157) if d==2 else F(3,4)
    return up(j*small**(d-1)*(t-h)*(1-(d-1)*m/2))


def extra(d,A,B,t):
    if A>=B:return addition(d,A,B,t)
    return up(B**d-A**d)+addition(d,B,A,t)


@cache
def root(d,vol):
    # Compute floor(2^28 / vol^(4+1/d)) via exact bisection.
    low=0
    high=2**28+1
    threshold=F(2**(28*d))/vol**(4*d+1)
    while high-low>1:
        mid=(low+high)//2
        if mid**d<=threshold:low=mid
        else:high=mid
    return low


# An independent integer enclosure of every cosine, using half angles.
# The step denominator is a power of two, so doubling an index eventually
# hits an axis. This needs no trigonometric or interval library.
N=1024
C=2**24
LIM=2**96
XGRID=8192


@cache
def half_angle(i):
    if i==0:return LIM,LIM
    if i==N//2:return 0,0
    if i>N//2:
        lo,hi=half_angle(N-i)
        return -hi,-lo
    lo,hi=half_angle(2*i)
    l=math.isqrt((LIM+lo)*LIM//2)
    h=math.isqrt((LIM+hi)*LIM//2)+1
    return l,h


def floor_cos(i):
    x,y=half_angle(i)
    assert x*C//LIM==y*C//LIM
    return x*C//LIM


COS=[floor_cos(i) for i in range(N+1)]
ORDER=[-a for a in COS[:N//2+1]]
SIN=COS[N//2::-1]


def cost(d,p):
    angle=H+p/6
    beta=angle/2 if d==2 else (F(50,157)*(1-p*p/8)+p*angle/2)/(1+p/2)
    return ceil(C*p*beta/(2*(1+p)))


def angle_row(d,R,B,S,T,M,H0):
    # Work in bin lattice units. k and i are integer half-turn fractions.
    R,B,S,T,M=[int(q*H0*100) for q in (R,B,S,T,M)]
    assert all(v%100==0 for v in (R,B,S,T))
    R,B,S,T=R//100,B//100,S//100,T//100
    vals=[0]*17
    mass=0
    for i in range(N,0,-1):
        dot=COS[i]
        h=max(C*(R-T)**2+2*(C+dot)*R*S,
              min(C*(R*R+S*S)+2*dot*R*j for j in (S,T)))
        L=math.isqrt(h//C)
        if L<B or L*100<M:continue
        fraction=C//N if d==2 else (COS[i-1]-1-COS[i])//2
        y=bisect_right(ORDER,-((M*C+100*L-1)//(100*L)))-1
        z=(R**2+L**2-T**2)*C//(2*B*L)
        turn=min(N//2,bisect_left(ORDER,1-z))
        assert y>=0 and 1<=turn<=N//2
        mass+=fraction
        for j in range(17):
            x=N*j//32
            g=min(x,y,(x+y-turn)//2)
            if d==2:prob=C//2+g*C//N
            elif g>=0:prob=C//2+SIN[g]//2
            else:prob=C//2+(g*11*C)//(7*N)
            vals[j]+=prob*fraction
    return mass,vals


def cap_index(low,high,R,B,J):
    delta=max(0,R**2-J**2)
    if low**2<=delta<=high**2:
        z=delta*XGRID**2/B**2
        x=math.isqrt(z.numerator//z.denominator)
    else:
        x=floor(min(XGRID*(s+delta/s)/(2*B) for s in (low,high)))
    return bisect_right(SIN,min(x,XGRID)*C//XGRID-1)-1 if x else 0


def rect(d,n,inner):
    a,c=(F(17,20),F(3,4)) if d==2 else (F(3,4),F(33,50))
    C0=4*n*n
    rhos=[(F(i,n),F(i+1,n)) for i in range(n)]
    radii=[(F(i,2*n),F(i+1,2*n)) for i in range(1,4*n)]
    D=F(7,22) if d==2 else H
    accepted=positive=score=0
    for (r,R),(s,T) in product(radii,radii):
        if T>r:continue
        tagged=inner and 2*c*r>=1
        if inner and (r<H or R>1 or (not tagged and s<1-r)):continue
        if not inner and (r<1 or R>H+c*s):continue
        K=R if tagged else F(1)
        M=max(K,H*(1+T))
        mass,row=angle_row(d,r,R,s,T,M,C0)
        for (u,U1),(p,P) in product(rhos[1:],rhos):
            def bound(x):return min(H/(1-c),(1-a*x)/(1-a))
            if inner:
                if r<U1 or min(U1*min(2*c,2-p),2*R-s)>1:continue
            elif (R>bound(U1) or R>1+a*(s-U1)
                  or U1*min(2*c,1+a-a*p)>1):continue
            accepted+=1
            highZ=up(bound(u),C0)
            corners=list(product((p,P),(u,U1)))
            charge=max(max(x*y,1-2*(1-x)*y) for x,y in corners)
            intercept=max(max(x*y,1-2*(1-x)*y)-a*x*y for x,y in corners)
            highX=min(highZ,up(max(U1,min(H*charge/(1-c),intercept/(1-a))),C0))
            if inner and r<(2-p)*U1:
                highX=max(highX,up(H*charge/(1-c),C0))
            v=up(highZ**d)+extra(d,highZ,highX,U1)
            v+=min(addition(d,highX,highX,P*U1),extra(d,highZ,highX,(1+P)*U1))
            if inner:
                v+=addition(d,highZ,R,R)
                radius=K if T<=2*r-1 else max(K,up((T-r+H)/(1-c),C0))
                v+=min(extra(d,R,radius,T),extra(d,highZ,radius,R+T))
            else:
                last=2*(T-r+H)
                v+=addition(d,highZ,T,R)
                v+=min(addition(d,T,last,T),addition(d,highZ,last,R+T))
            off=min(R,(1+T)/2,H+T-(1-c)*(r if tagged else 1)) if inner else R
            J=max(U1,T,off-(1-P)*u)
            if d==2 and not inner:J=max(J,2*R-1-a*s+a*P*U1)
            k=cap_index(u,(1+P)*U1,r,R,up(J,C0))
            x=F(k*32,N)
            before=row[floor(x)]
            prob=before+(row[ceil(x)]-before)*(x-floor(x))
            angular=down(down(H+D*p/2)*down(max(F(0),prob-mass*cost(d,P))/(C*C)))
            ri=floor(U*(R**d-r**d)*(T**d-s**d))
            ui=floor(U*(P**d-p**d)*(U1**(2*d)-u**(2*d)))
            amt=ri*ui*int(S*angular)*root(d,v)
            if amt>0:positive+=1
            score+=amt
    return accepted,positive,score


def check_published(d):
    # Independent elementary lower bound on Gamma(13/3) using the
    # integral of the degree-255 Taylor minorant to exp(-x) on [0,64].
    lower=sum(F((-1)**j*4**(13+3*j)*3,(13+3*j)*math.factorial(j)) for j in range(256))
    assert 9<lower<10
    # Machin's identity gives pi < 3.141592653589794.
    def atan(k,j):return sum(F((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(j))
    pi=16*atan(5,17)-4*atan(239,4)
    coefficient=F(478731104759,10**12)
    assert (lower/12)**3>coefficient**3*(4*pi/3)
    path,base,coef,out=(("planar.txt",F("0.28262688617876009217519"),F(105,128),282688689585)
                         if d==2 else ("spatial.txt",F("0.3001944878351022327707387016144196015"),
                                       coefficient,300257616236))
    rows=Path(__file__).with_name(path).read_text().splitlines()
    a,b,c=[int(row.split("floor")[0].split()[-1]) for row in rows[1:4]]
    assert a+b==c
    amount=base+c*coef/(2**117)
    assert floor(amount*10**12)==out
    for z,row in zip((a,b,c),rows[1:4]):
        assert floor(coef*z*10**17/2**117)==F(row.split()[-1])*10**17
    print("checked supplied numerators d",d,"conditional endpoint /1e12",out)


if __name__=="__main__":
    assert __debug__
    d,n=map(int,sys.argv[1:])
    check_published(d)
    sample=sys.stdin.read()
    assert len(sample.splitlines())==5 and "dimension %d subdivisions %d " % (d,n) in sample.splitlines()[0]
    for inner,row in zip((False,True),sample.splitlines()[1:3],strict=True):
        computed=rect(d,n,inner)
        assert tuple(map(int,row.split()[1:4]))==computed,(row,computed)
        print("independent rational rectangles",d,n,inner,*computed)
