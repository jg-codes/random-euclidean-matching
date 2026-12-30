"""Separate array-based cross-check of triple.py with floating-point formulas.

Use NumPy with Python 3. Run python3 -B check_triple.py FILE.json ...
This program is not used to certify any lower bound.
"""
import json
import sys
import numpy as np
from numpy import arccos, arcsin, maximum as hi, minimum as lo, pi, sqrt

def pairs(spec):
    edges=np.concatenate([np.linspace(a,b,n,endpoint=False) for a,b,n in spec]+[[spec[-1][1]]])
    return np.column_stack((edges[:-1],edges[1:]))

def evaluate(d,a,c,n,m,q):
    a,c=a/100,c/100
    beta=2+1/d
    # rho now ranges over all shortest-to-middle ratios.
    S=pairs([(0,1,3*n)])
    r,t=pairs([(0,.10,n),(.10,.30,n),(.30,.75,n*2//3),(.75,1.5,n//3),(1.5,4,n//4),(4,16,n//8)]).T[:,:,None]
    def cosine(x,y,L):
        return np.clip((x*x+L*L-y*y)/(2*x*L),-1,1)
    def overlap(x,y,L):
        # Evaluate both dimensions from cap volumes, without the 3D polynomial.
        def cap(x,y):
            g=cosine(x,y,L)
            if d==2:return x*x*(arccos(g)-g*sqrt(1-g*g))/pi
            return x**3*(1-g)**2*(2+g)/4
        return cap(x,y)+cap(y,x)
    def setup(r,s,t):
        Y=lo(c,(1+a*(1-s))/2)
        slack=hi(1-c-r/2,(1-a)*(1-r)/2)
        def radius(price,nn):
            C=hi(1,2*price)
            B=hi(C,lo(price/(1-c),(2*price-a*nn)/(1-a)))
            return (lambda k:hi(C,lo(B,lo(price+c*k,2*price+a*(k-nn))))),B,C,price,2*price-a*nn
        return radius(r/2+hi(t-slack,0),r),*radius(Y+t,1)[:2],Y+t

    total=0.
    for l,h in S:
        c0=.5*l
        wt=1.5*((h**3-l**3)/3+(h**4-l**4)/8)/(4*pi/3)**(1/3) if d==3 else (1-arccos(c0)/pi)*(h*h-l*l)/sqrt(pi)
        xl,zl,end0,_=setup(l,h,r)
        xu,zu,end,price=setup(h,l,t)
        xl,xbl,xcl,xml,xol=xl
        xu,xbu,xcu,xmu,xou=xu
        k=np.linspace(max(l,1/(2*c)),end,m+1,axis=-1)[:,0,:]
        X,Z=xu(k),zu(k)
        envelope=2*X**d+Z**d-overlap(X,X,h)-overlap(X,Z,1)
        for j in range(q):
            L=X+h*j/q
            R=X+h*(j+1)/q
            p=np.clip(1-2*(overlap(X,R,h)-overlap(X,L,h))/(R**d-L**d),-1,1)
            u=np.clip(1-2*(overlap(Z,R,1)-overlap(Z,L,1))/(R**d-L**d),-1,1)
            if d==2:
                p=np.cos(pi*(1-p)/2)
                u=np.cos(pi*(1-u)/2)
            if d==2:
                alpha,xi,theta=arccos(p),arccos(u),arccos(c0)
                prob=(hi(0,alpha+xi-theta)**2-hi(0,abs(alpha-xi)-theta)**2)/(4*pi*(pi-arccos(.5*h)))
            else:
                A=c0
                D=u
                C=p
                ad=A*D
                base=(1-C)*hi(0,A-D)/2
                rt=sqrt(hi(1e-40,(1-A*A)*(1-D*D)))
                g=sqrt(hi(0,rt*rt-(C-ad)**2))
                T=arccos(np.clip((C-ad)/rt,-1,1))
                V=arccos(np.clip(((1-ad)*(C-ad)-rt**2)/(rt*hi(1-C,1e-20)),-1,1))
                W=arccos(np.clip(((1+ad)*(C-ad)+rt**2)/(rt*(1+C)),-1,1))
                K=(2*g-2*(C+ad)*T-(1-C)*abs(A-D)*V+(1+C)*abs(A+D)*W)/(4*pi)
                prob=(base+np.where(g>0,K,0))/(1+.5*h)
            envelope-=((X+l*(j+1)/q)**d-(X+l*j/q)**d)*prob
        volumes=np.minimum.accumulate(envelope[:,::-1],axis=1)[:,::-1]
        p,K=k[:,:-1],k[:,1:]
        xx=xl(p)
        zz=zl(p)
        cost1=arcsin(.5*h/xx)/pi
        cost2=arccos(cosine(zz,1,hi(xx,sqrt(hi(0,zz**2-1)))))/(2*pi)
        rx=lo(sqrt(2),p/xu(p))
        rz=lo(1,K/zl(K))
        gain=lo(cost2,hi(0,rx-rz)/(4*pi))
        alpha=.5-cost1-cost2+d/(d+1)*gain
        if d==3:alpha+=3/40*rx**2*(cost1+cost2-gain)

        lin=p/zu(p)*(3/16 if d==3 else 1/(3*pi))
        ws=(alpha+lin)*p**d
        initial=volumes[:,0:1]*(2/beta)
        rate=initial
        v=rate/(rate+ws)
        rate=2/beta*(volumes[:,0:1]+np.sum(np.diff(volumes,axis=1)*v**3*(3*v-2),axis=1,keepdims=True))
        rate=hi(.7*initial,rate)
        def factor(u):return (1+(u*p**d)/rate)**-3
        prev=np.maximum.accumulate(factor(alpha+lin)[:,::-1],axis=1)[:,::-1]
        # Recombine the volumes by the equivalent nonnegative coefficients.
        mult=-np.diff(prev,prepend=1.,append=0.,axis=1)
        F=(mult*volumes).sum(axis=1,keepdims=True)
        # Active y sectors for obtuse anchor triangles.
        li=hi(p,hi((xcu-xml)/c,(xcu-xol)/a))
        ri=lo(K,xbl)
        x0=xl(li)
        z1=zu(ri)
        dx=(x0+min(a,c)*hi(0,ri-li))**d-x0**d
        gam1=arccos(.5*l/xu(ri))
        gam2=arccos(cosine(x0,z1,sqrt(1+l*l)))
        phi=lo(1,ri/xl(ri))
        theta=np.arctan2(1,l)
        massangle=(pi/2)/(pi-arccos(.5*h)) if d==2 else 1/(1+.5*h)
        prior=prev
        angle=hi(gam1,gam2)
        for frac in [1/2,3/4,1]:
            cov=angle/pi+frac*phi/3 if d==2 else .5-.5*np.cos(angle)+frac*phi*pi/6
            free=hi(0,1-theta/(2*pi)-cov)
            density=alpha+lin+(.5-alpha)*frac**d
            now=lo(prior,factor(density))
            F-=(massangle*dx*free*(prior-now)).sum(axis=1,keepdims=True)
            prior=now

        # Average rotation cost of covering both caps on the z sphere.
        cs=np.linspace(-1,h/2,97)
        weights=(-np.diff(arccos(cs)) if d==2 else np.diff(cs))
        tilt=np.arctan2(h*sqrt(1-cs**2),1-h*cs)
        tilt=np.average(tilt[1:],weights=weights)/(2*pi)
        left,right=hi(p,hi(1,price/c)),lo(K,end0)
        z0=zl(left)
        slope=np.where((a>=c)&((a-c)*right<=a-price),a,min(a,c))
        mass=(z0+slope*hi(0,right-left))**d-z0**d
        L=lo(1+h,hi(1,sqrt(hi(0,z0*z0-xu(right)**2))))
        tilt=np.where(z0>=xu(right)+1,0,tilt)
        clear=z0>=xu(right)+1+h
        angle=arccos(hi(0,cosine(z0,xu(right),L)))
        rho=lo(1,right/zl(right))
        current=prev
        good0=np.where(clear,1,hi(0,1-tilt-(angle/pi if d==2 else .5-.5*np.cos(angle))))
        saving=0
        for frac in [1/3,1/2,2/3,5/6,1]:
            cap=(angle/pi+frac*rho/3 if d==2 else .5-.5*np.cos(angle+2*arcsin(frac*rho/2)))
            good=np.where(clear,1,hi(0,1-cap-tilt))
            density=alpha+lin+(.5-alpha)*frac**d
            if d==2:density=hi(density,(.5+lin)*(1+3*frac/pi)/2)
            now=lo(prev,factor(density))
            saving+=good*(prev-now)
            prev=now
        c0=alpha+lin
        rad=3*c0*(((left+right)/2)**d-p**d)/(rate+c0*(3*K**d-2*p**d))
        saving+=rad*(good0*current-saving)
        F-=(mass*saving).sum(axis=1,keepdims=True)
        total+=wt*np.sum((t-r)*rate**(-beta)*np.exp(2*(1-F/rate)+(1-.5772156649015329)/d))
    return float(total)

if __name__=='__main__':
    for fn in sys.argv[1:] or ('triple2.json','triple3.json'):
        x=json.load(open(fn))
        f=evaluate(*(x[k] for k in ('d','a','c','n','m','q')))
        v=x['floor']/x['denominator']
        print(fn,v,f,'relative difference',1-v/f,flush=True)
        if not v<f<1.002*v:raise ArithmeticError("Unexpected discrepancy")
