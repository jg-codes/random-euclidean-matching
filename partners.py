"""Directed integer sums for the layer-cake gain and a positive-event density.
All lengths and volumes entering edge tests use scale U. ANG=pi bracket.
Every integer division is floor unless explicitly rounded upward.
"""
import json
from math import isqrt, factorial
from fractions import Fraction as Q
import sys
U = 10**8
PL, PH = 314159265, 314159266
S = 10**23
def need(test):
    if not test: raise ArithmeticError("arithmetic guard")
def up(a,b):
    return -((-a)//b)
def constants():
    def atan(k):
        lo=sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(10))
        return lo,lo+Q(1,21*k**21)
    a,b=atan(5)
    c,e=atan(239)
    need(Q(PL,U)<16*a-4*e<16*b-4*c<Q(PH,U))
    # Gamma(7/2)=15 sqrt(pi)/8 and Gamma(10/3)=28 Gamma(1/3)/27.
    need(Q(33233,10000)**2 < Q(15,8)**2*Q(PL,U))
    g=3*sum(Q((-1)**k*2**(3*k+1),(3*k+1)*factorial(k)) for k in range(40))
    need(28*g/27>Q(2778,1000))
def cubert(n):
    x=1<<((n.bit_length()+2)//3)
    while True:
        y=(2*x+n//(x*x))//3
        if y>=x:return x
        x=y
def sqrt_up(n):
    return isqrt(n-1)+1
def run(d,N,M):
    need(N>0 and M>0 and d in (2,3))
    a,c,gl,vl=(85,75,33233,PL) if d==2 else (70,63,27780,4*PL//3)
    D=d
    # prefactor for two triangle directions and one full vertex fan,
    # including radial integration. gl/10000 lower-bounds Gamma(3+1/d).
    cf=Q(d*d*vl**3*gl,2*U**3*10000)
    def root(x):
        return isqrt(x*U) if d==2 else cubert(x*U*U)
    def psi(z):
        return max(up((100-c)*z,100),up((100-a)*z+a*U,200))
    def tube(L,R,perimeter):
        if d==2:
            return up(R,2)+up(perimeter*L,U)+up(PH*L**2,U**2)
        return up(R*L,U)+up(PH*perimeter*L*L,2*U**3)+up(4*PH*L**3,3*U**3)
    def layers(t,T,B,R,perimeter):
        # cap endpoint g_j is constant on each radial/angular cell.
        gap=t//2-B
        if gap<=0:return 0,0
        total=0
        for j in range(1,M+1):
            g=B+up(j*gap,M)
            L=up(g*100,100-c)
            A=tube(max(L,T),R,perimeter)
            k=(t-g)*100//c
            w=vl*k**D//(2*U**D)
            wi=vl*min(k,max(0,L-T))**D//(2*U**D)
            h=A-wi
            need(h>0 and k>0 and w>=wi)
            # h is an upper bound, w is a lower bound. Difference decreases in h.
            # x^(-3-1/d) scaled by S, first rounded down, second up.
            u=h+w
            term=S*U**4//(h**3*(root(h)+1))-up(S*U**4,u**3*root(u))
            total+=max(0,term)
        # Last event suffices for a strict improvement, even if layers overlap.
        prob=S*U**3//h**3-up(S*U**3,u**3)
        return gap*total//(U*M),max(0,prob)

    sectors=['third','other','edge-near','edge-far','short-edge']
    gain=[0]*len(sectors);density=[0]*len(sectors)
    # Four successive ranges at constant relative resolution.
    grid=[(U+(U*k)//N,U+(U*(k+1))//N) for k in range(N)]
    radii=[(s*left,s*right) for s in (1,2,4,8) for left,right in grid]
    for r,R in grid:
        r-=U;R-=U
        P=min(c*U//100,up((100+a)*U-a*r,200))
        # Lower angular mass. Jensen upper bound on the mean perimeter.
        angle=U+(r*U+r**3//(24*U))//PH if d==2 else U+r//2
        cross=up(4*U**2*R,PL) if d==2 else U*R
        perimeter=U+R+sqrt_up(U**2+R**2+cross)
        fan=(3*U-R)//6
        for t,T in radii:
            b1=max(P,psi(T))
            b2=min(max(P,psi(T+U+R)),P+max(up(2*(100-c)*T-100*r,200),up((100-a)*(T-r),200)))
            b3=max(P,psi(sqrt_up(T*T+U**2//4)))
            b4=max(P,psi(sqrt_up(T*T+U**2)))
            far=sqrt_up(T*T+up(R**2,4))
            b5=P+max(up(2*(100-c)*far-100*r,200),up((100-a)*(far-r),200))
            need(b1<=b2)
            edge=U**3//(2*PH*t) if d==2 else U**2//(4*t)
            # area densities of normal fans divided by d V_d t^(d-1)
            weights=(fan,U-fan,edge,edge,edge*r//U)
            common=(R-r)*(T-t)*(r*t)**(d-1)*angle
            for i,b in enumerate((b1,b2,b3,b4,b5)):
                v,m=layers(t,T,b,R,perimeter)
                w=common*weights[i]
                gain[i]+=w*v//(U**(2*d+2))
                density[i]+=w*m//(U**(2*d+2))
    def decimal(x):
        return '0.'+str(int(x*10**17)).zfill(17)
    gi=cf*sum(gain)/S
    count=cf*sum(density)*20000/(gl*S)
    need(0<gi<1 and 0<3*count<1)
    return dict(d=d,N=N,M=M,gain=decimal(gi),participation=decimal(3*count),
                by_sector={k:decimal(cf*x/S) for k,x in zip(sectors,gain,strict=True)})
if __name__=="__main__":
    constants()
    for dim in [2,3]:
        print(json.dumps(run(dim,*map(int,sys.argv[1:] or [144,32]))),flush=True)
