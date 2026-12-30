"""Numerical diagnostics for TILTED.md. None supplies a directed input.

Requires NumPy and python-flint. Run in the directory containing both scripts.
"""
from itertools import product
from math import pi
import numpy as np
from flint import arb
import tilted2 as plane
import tilted3 as space

def demand(ok, name):
    if not ok:
        raise ArithmeticError(name)

def caps(rng):
    # Uniform polar cosines. Integrate the admissible azimuth directly.
    z,w=np.polynomial.legendre.leggauss(160)
    z,w=(z+1)/2,w/2
    T=np.outer(w,w)
    worst=0
    samples=rng.random((220,3))
    samples[:40,1]=samples[:40,0]
    for a,b,c in samples:
        u=b+(1-b)*z[:,None]
        v=c+(1-c)*z[None,:]
        co=(a-u*v)/np.sqrt((1-u*u)*(1-v*v))
        direct=(1-b)*(1-c)*np.sum((1-np.arccos(np.clip(co,-1,1))/pi)*T)/4
        low,high=[float(space.conv(arb(a),arb(b),arb(c),flag)) for flag in [False,True]]
        worst=max(worst,low-direct,direct-high)
    print("Spherical cap convolution, maximum discrepancy",worst)
    demand(worst<.00008,"spherical cap probability")
    # Integrate the length of the allowed subset at fixed first angle.
    a,b,c=(rng.random((3,2000,1))/4)
    t=c*(2*z-1)
    rem=np.maximum(0,np.minimum(b,t-a)+b)+np.maximum(0,b-np.maximum(-b,t+a))
    direct=2*c*np.sum(rem*w,axis=1,keepdims=True)
    calc=np.array([float(plane.companion(arb(A),arb(B),arb(C))) for A,B,C in zip(a[:,0],b[:,0],c[:,0])])
    err=np.max(abs(calc-direct[:,0]))
    print("Circular cap convolution, maximum discrepancy",err)
    demand(err<.00002,"circular cap probability")

def recursion(rng):
    # Discrete Poisson test, conditioned on a void in a fixed excluded region.
    # Categories 0,1,>=2 suffice, since co-located points serve each other.
    n=7
    states=np.array(list(product(range(3),repeat=n)))
    present=states>0
    worst=1.
    for i in range(120):
        d=2+i%2
        y=rng.normal(size=(n,d))
        ranks=np.argsort(np.linalg.norm(y,axis=1))
        y=y[ranks]
        dis=np.linalg.norm(y[None,:,:]-y[:,None,:],axis=2)
        h=np.sort(2.6*rng.random(n))
        G=(rng.random(n)<.65)
        G[0]=True
        G[-1]=False
        W=~G & (rng.random(n)<.7)
        W[-1]=True
        rate=.03+1.6*rng.random(n)
        probs=np.array([np.exp(-rate),rate*np.exp(-rate),1-(1+rate)*np.exp(-rate)])
        # Exact success probability under the finite count categories.
        weight=np.prod(probs[states,np.arange(n)[None,:]],axis=1)
        good=np.any(present[:,W],axis=1)
        for k in np.flatnonzero(G):
            near=(dis[k]<h[k]) & (np.arange(n)!=k)
            good &= (states[:,k]!=1) | np.any(present[:,near],axis=1)
        exact=weight[good].sum()
        # Sweep estimate with only larger radii allowed as companions.
        V=((dis<h[:,None]) & (np.arange(n)[None,:]>np.arange(n)[:,None]))@rate
        lower=(1-np.exp(-np.sum(rate[W])))*np.exp(-np.sum(rate[G]*np.exp(-V[G])))
        worst=min(worst,exact-lower)
    print("Finite Poisson configurations, minimum margin",worst)
    demand(worst>=-1e-12,"sweep")

def witness(rng):
    a,b=rng.random((2,200000))/2
    j=np.maximum(a,b)+rng.random(a.size)*np.minimum(a,b)
    m=np.min(j*(1-j)-(.5*(a+b)-2*a*b))
    demand(m>=0,"blocked proportions")
    t=rng.random(a.size)
    u=10*rng.random(a.size)
    chord=t*(-np.expm1(-u))+t*(1-t)*(1-(1+u)*np.exp(-u))
    n=np.min(-np.expm1(-u*t)-chord)
    print("Witness factors, minimum margins",m,n)
    demand(n>=-1e-12,"quadratic witness")
    # Compare weighted exponential Jensen directly on discrete intensity laws.
    u=10*rng.random((20000,12))
    L=rng.random((20000,12)); L/=np.sum(L,axis=1,keepdims=True)
    V=rng.random((20000,1))
    C=.2+.5*(-np.expm1(-V*u))
    m=np.sum(L*u*C,axis=1)/np.sum(L*u,axis=1)
    gap=np.sum(L*(np.exp(u*C)-np.exp(m[:,None]*u)),axis=1)
    print("Tilted intensity Jensen, minimum margin",np.min(gap))
    demand(np.min(gap)>=-1e-11,"tilted Jensen")
    for step in range(3):
        tilted=L*u*np.exp(u*m[:,None])
        new=np.sum(tilted*C,axis=1)/np.sum(tilted,axis=1)
        gap=np.sum(L*(np.exp(u*C)-np.exp(new[:,None]*u)),axis=1)
        print("Rate iteration",step+2,"minimum improvement and margin",np.min(new-m),np.min(gap))
        demand(np.min(new-m)>=-1e-12 and np.min(gap)>=-1e-11,"iterated intensity tilt")
        m=new

def angles(rng):
    # Independently integrate by clipping allowed strips in the angular square.
    size=200000
    a=.85
    x=rng.random(size)/2
    b=1-x/a
    s=1+x*rng.random(size)/(1-a)
    r=1+(s-1)*rng.random(size)
    t=1+b*rng.random(size)
    delta=rng.random(size)*np.arccos((1+t*t-b*b)/(2*t))/(2*pi)
    def angle(i,u=None):
        h=b+(i-1)/a
        z=i*i-h*h
        if u is None:u=np.sqrt(np.maximum(1,z))
        return np.arccos(np.clip((z+u*u)/(2*i*u),0,1))/(2*pi)
    A,B,C=angle(r),angle(s),angle(1)
    g=angle(s,r)
    g=np.where(g>=B-A+C,g,B)
    u=np.maximum(0,delta+angle(r,t)-A)
    v=np.maximum(0,delta+angle(s,t)-B)
    eta=(rng.random(size)*2-1)*A
    l1,r1=A+u+np.maximum(0,eta),1-A+np.minimum(0,eta)
    l2,r2=B+v+np.maximum(0,eta),1-B+np.minimum(0,eta)
    f=lambda y:.5*np.maximum(0,y)**2
    def support(th):
        return f(r2-l1-th)-f(l2-l1-th)-f(r2-r1-th)+f(l2-r1-th)
    direct=support(g)-support(1-g)+support(g-1)-support(-g)
    pred=f(1-A-B-g-u-np.abs(eta))+f(1-A-B-g-v-np.abs(eta))
    w=np.max(abs(direct-pred))
    print("Planar angular strips, maximum discrepancy",w)
    demand(w<1e-13,"planar angle triangles")

def cell_means(rng):
    # Integrate genuine cell quantities without the secant, gradient or ratio
    # estimates. Gaussian tensor quadrature is only a numerical cross-check.
    t,w=np.polynomial.legendre.leggauss(7)
    t,w=(1+t)/2,w/2
    ww=w[:,None,None]*w[None,:,None]*w[None,None,:]
    u,v,z=t[:,None,None],t[None,:,None],t[None,None,:]
    def cap(c,d):
        return ((np.arccos(c)-c*np.sqrt(1-c*c))/pi if d==2 else (1-c)**2*(2+c)/4)
    def out(R,i,h,d):
        return h**d*(1-cap((h*h+i*i-R*R)/(2*h*i),d))-R**d*cap((R*R+i*i-h*h)/(2*R*i),d)
    def P(lo,mu,hi,z,Z,M):
        return float(space.pers(*map(arb,[lo,mu,hi,z,M,Z])))
    def R(lo,mu,hi,z,Z,M):
        return float(space.ratiolow(*map(arb,[lo,mu,hi,z,M,Z])))
    for d,a,B in [(2,.85,.5),(3,.75,.32)]:
        mins=[1e6]*5
        for ell in range(1200):
            n=int(rng.integers(10,110))
            dx=B/n
            x0=dx*int(rng.integers(0,n))
            x1=x0+dx
            x=x0+dx*u
            X=.75*(x1**4-x0**4)/(x1**3-x0**3)
            i=int(rng.integers(0,n))
            j=i if ell%4==0 else int(rng.integers(i,n))
            p,q=i/n,(i+1)/n
            l,h=j/n,(j+1)/n
            t=p+(q-p)*v
            if i==j:
                s=t+(q-t)*z
                wt=ww*x*x*(1-v)
                tm,sm=(p+p+q)/3,(p+q+q)/3
            else:
                s=l+(h-l)*z
                wt=ww*x*x
                tm,sm=(p+q)/2,(l+h)/2
            wt=wt/np.sum(wt)
            mean=lambda val:float(np.sum(wt*val))
            r0,r1=1+x0*p/(1-a),1+x1*q/(1-a)
            s0,s1=1+x0*l/(1-a),1+x1*h/(1-a)
            a0,a1=x0*(1-q)/a,x1*(1-p)/a
            b0,b1=x0*(1-h)/a,x1*(1-l)/a
            rm,sm0=1+X*tm/(1-a),1+X*sm/(1-a)
            am,bm=X*(1-tm)/a,X*(1-sm)/a
            rt,st=1+x*t/(1-a),1+x*s/(1-a)
            aa,bb=x*(1-t)/a,x*(1-s)/a
            hr,hs=rt-aa,st-bb
            Q=rt**d+out(rt,rt,hr,d)+out(rt,st,hs,d)
            g=(rt*rt+st*st-hs*hs)/(2*rt*st)
            cg=R(b0,bm,b1,r0,r1,rm)+.5*(R(r0,rm,r1,s0,s1,sm0)-P(b0,bm,b1,r0*s0,r1*s1,rm*sm0-(r1-r0)*(s1-s0)/4))
            if d==2:
                C=float(plane.capmean(*map(arb,[r0,r1,a0,a1,rm,am])))
                y=np.maximum(1,np.sqrt(np.maximum(0,rt*rt-hr*hr)))
                angle=np.arccos((rt*rt+y*y-hr*hr)/(2*y*rt))/(2*pi)
                angular=C-mean(angle)
                A=float(plane.qpart(*map(arb,[r0,r1,rm,r0,r1,rm,a0,a1,am])))
                D=float(plane.qpart(*map(arb,[r0,r1,rm,s0,s1,sm0,b0,b1,bm])))
                qhat=rm*(r1+r0)-r1*r0+A+D
            else:
                C=am+.5*(1/rm-P(a0,am,a1,r0,r1,rm))
                angular=mean((rt*rt+1-hr*hr)/(2*rt))-C
                r2=rm*(r1+r0)-r1*r0
                A=float(space.h3(*map(arb,[p,q,rm-am,a,x0,x1])))
                D=float(space.h3(*map(arb,[l,h,sm0-bm,a,x0,x1])))
                qhat=A+D+.75*(r2*(am+bm)+(r1*r1-r0*r0)*(a1+b1-a0-b0)/4)-.25*(am**3+bm**3)
                qhat+=3/16*(P(r0*r0-a1*a1,r2-am*am,r1*r1-a0*a0,r0,r1,rm)+P(r0*r0-b1*b1,r2-bm*bm,r1*r1-b0*b0,s0,s1,sm0))
            margins=[qhat-mean(Q),mean(g)-cg,angular,1e-11-abs(mean(rt)-rm),1e-11-abs(mean(st)-sm0)]
            mins=np.minimum(mins,margins)
        print(d,"D cell mean minima",mins)
        demand(np.min(mins)>-1e-10,"cell means")

if __name__=="__main__":
    rng=np.random.default_rng(2026113)
    caps(rng)
    recursion(rng)
    witness(rng)
    angles(rng)
    cell_means(rng)
    print("Diagnostic checks passed")
