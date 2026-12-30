"""Non-directed NumPy diagnostic, separate implementation of the slab sums.

Spherical union kernel evaluated by quadrature in angle, 3D overlap via
the factored polynomial. This does not certify rounding or the proof.
"""
import json
from pathlib import Path
import numpy as np
from numpy import maximum as mx, minimum as mn, sqrt, cos, sin, arccos, pi

def arc(x):
    return arccos(np.clip(x,-1,1))

def angular_table(d):
    # Recompute the table by accumulating one shell at a time.
    rows=np.arange(257)[:,None]/32.
    cols=np.arange(49)[None,:]/16.
    a=0
    for z in np.arange(96)/96:
        w=z+1/96
        u=z*(rows+cols*z)/sqrt((1-z*z)*(1+z))
        if d==2:
            a+=mx(0,1-3*u/pi)**2*(1-z*z)/18
        else:
            x=mn(1,u)
            a+=sqrt(4*(1+w)/(3+w))*(1-z*z)**1.5*(1-x)**2*(1-x/3)/(4*pi)
    return a/96

def overlap(d,x,y,h):
    if d==3:
        partial=(x+y-h)**2*(h*h+2*h*(x+y)-3*(x-y)**2)/(16*h)
        return np.where(h>=x+y,0,np.where(h<=abs(x-y),mn(x,y)**3,partial))
    u=arc((x*x+h*h-y*y)/(2*x*h))
    v=arc((y*y+h*h-x*x)/(2*y*h))
    return (x*x*(u-sin(2*u)/2)+y*y*(v-sin(2*v)/2))/pi

nodes,weights = np.polynomial.legendre.leggauss(12)
def joint(d,p,v,r0,r1):
    if d==2:
        t=arc(r0/2)/pi
        return (mx(0,p+v-t)**2-mx(0,abs(p-v)-t)**2)/(4*(1-arc(r1/2)/pi))
    A,C,D=r0/2,np.clip(1-2*p,0,1),np.clip(1-2*v,-1,1)
    r=sqrt((1-A*A)*(1-D*D))
    q=A*D
    base=(1-C)*mx(A-D,0)
    part=(abs(C-q)<r) & (r*(1-C)>=1/16384) & (r*(1+C)>=1/16384)
    t=arc((C-q)/mx(r,1e-18))
    correction=0
    for u,w in zip(nodes,weights):
        angle=t*(u+1)/2
        y=q+r*cos(angle)
        correction+=w*(y-C)*(r*sin(angle))**2/mx(1e-18,1-y*y)
    return (base+np.where(part,correction*t/(2*pi),0))/(2+r1)

def check(data):
    d,n,m,q,b=[data[k] for k in ('dimension','n','m','q','b')]
    a,c=(.85,.75) if d==2 else (.75,.66)
    table=angular_table(d)
    R0=np.linspace(0,1,3*n+1)[1:]
    R=R0*(1.75-.75*R0)
    T=np.concatenate([np.linspace(l,r,i,endpoint=False) for l,r,i in (
        (0,.1,n),(.1,.3,n),(.3,.75,2*n//3),(.75,1.5,n//3),(1.5,3,n//5))]+[[3.]])
    tl,th=T[:-1,None],T[1:,None]
    def make(r,s,t):
        x=r/2+mx(0,t-mx(1-c-r/2,(1-a)*(1-r)/2))
        z=mn(c,(1+a*(1-s))/2)+t
        def rad(price,nn):
            b0=2*price-a*nn
            C=mx(1,2*price)
            B=mx(C,mn(price/(1-c),b0/(1-a)))
            return lambda k:mx(C,mn(B,mn(price+c*k,b0+a*k))),B,C,price,b0
        return rad(x,r),rad(z,1.)
    def loss(P,Q,l,h,u):
        # P,Q contain lower and upper radii. l,h are distance endpoints.
        p0,p1=P
        r0,r1=Q
        pa=p0*p0-r1*r1+l*l
        pb=p1*p1-r0*r0+h*h
        ta=p0*p0+r0*r0-h*h
        den0,den1=2*p0*l,2*p1*h
        A=np.clip(pa/den1,0,1)
        AH=np.clip(pb/den0,0,1)
        tau=mn(ta/den0,ta/den1)
        nu=k/(2*h)
        s=sqrt(mx(1e-30,1-A*A))
        i=np.floor(np.clip(32*tau/s,0,256)).astype(int)
        j=np.where(tau>=0,np.floor(mn(48,16*nu/s)),0).astype(int)
        angular=table[i,j]
        w=mx(0,-tau)
        z=mn(1,w/nu)
        I=w*(z*z/2-z**4/4)-nu*(z**3/3-z**5/5)
        if d==3:
            return u*(s*angular+3*I/8)
        J=w*(z*z/2-z**4/8-z**6/48)-nu*(z**3/3-z**5/10-z**7/56)
        s0=sqrt(1-AH*AH)
        extra=sqrt(mx(0,2*u*z*I))/3
        extra=mn(extra,np.where(s0>=1/2048,2*u*J/(3*pi*mx(s0,1e-6)),1e10))
        return u*angular+extra

    totals=np.zeros(3)
    for r,s in zip(R,R[1:]):
        if d==3:
            wt=((s**3-r**3)/2+3*(s**4-r**4)/16)/(4*pi/3)**(1/3)
        else:
            wt=(s*s-r*r)*(1-arc(r/2)/pi)/sqrt(pi)
        xl,zl=make(r,s,tl)
        xu,zu=make(s,r,th)
        def start(low,high,h):
            return mx(mx(low[3],1-high[3])/c,mx(h,(1-high[4])/a))
        sx,sz=start(xl,xu,r),start(zl,zu,1.)
        k0=mx(max(r,.5/c),mn(zu[1],np.where(xu[1]<=xl[2],sz,mn(sx,sz))))
        knots=k0+(zu[1]-k0)*np.linspace(0,1,m+1)[None,:]
        X,Z=xu[0](knots),zu[0](knots)
        yy,zz=overlap(d,X,X,s),overlap(d,X,Z,1)
        H=2*X**d+Z**d-yy-zz
        for j in range(q):
            Y=X+s*(j+1)/q
            den=Y**d-(X+s*j/q)**d
            y,z=overlap(d,X,Y,s),overlap(d,Z,Y,1)
            p,v=np.clip((y-yy)/den,0,.5),np.clip((z-zz)/den,0,1)
            H-=joint(d,p,v,r,s)*((X+r*(j+1)/q)**d-(X+r*j/q)**d)
            yy,zz=y,z
        H=np.minimum.accumulate(H[:,::-1],axis=1)[:,::-1]
        k,K=knots[:,:-1],knots[:,1:]
        P=(xl[0](k),X[:,1:])
        Q=(zl[0](k),Z[:,1:])
        def active(low,high,start):
            l,u=mx(k,start),mn(K,high[1])
            v=high[0](u)
            step=mx(0,u-l)*np.where(low[4]+a*l>=high[3]+c*l,c,a)
            return v**d-mx(0,v-step)**d,mn(1,u/low[0](u))
        dx,ux=active(xl,xu,sx)
        dz,uz=active(zl,zu,sz)
        def pair(l,h):
            return dx*loss(P,Q,l,h,ux)+dz*loss(Q,P,l,h,uz)
        deficit=2*dx*loss(P,P,r,s,ux)+pair(1,1)
        for j in range(b):
            if d==3:
                l,h=sqrt(1+r*(2+r)*j/b),sqrt(1+s*(2+s)*(j+1)/b)
            else:
                ca,cb=cos(arc(-s/2)*(j+1)/b),cos(arc(-r/2)*j/b)
                l=sqrt(max(1,1+r*r+2*min(r*ca,s*ca)))
                h=sqrt(max(1,1+s*s+2*max(r*cb,s*cb)))
            deficit+=pair(l,h)/b
        x,z=P[0],Q[0]
        f=mx(x,sqrt(mx(0,z*z-1)))
        c1=np.arcsin(s/(2*x))/pi
        c2=arc((z*z+f*f-1)/(2*z*f))/(2*pi)
        chi=mn(sqrt(2),k/X[:,:-1])
        delta=mn(c2,mx(0,chi-mn(1,K/zl[0](K)))/(4*pi))
        penalty=c1+c2-d*delta/(d+1)
        if d==3:
            penalty-=3*chi**2*(c1+c2-delta)/40
        w=k**d*(.5+k/Z[:,:-1]*(3/16 if d==3 else 1/(3*pi)))
        low=w-k**d*penalty
        V=H[:,:1]
        scale=2*d/(2*d+1)
        R0=V*scale
        v=R0/(R0+w)
        dh=np.diff(H,axis=1)
        rate=mx(R0*.7,scale*(V+(dh*v**3*(3*v-2)).sum(axis=1,keepdims=True)))
        base=(1+w/rate)**-3
        top=(1+low/rate)**-3
        slope=base*3*d*(K-k)*low/(k*(rate+low*(1+3*((K/k)**d-1))))
        extra=(top-base)*deficit/penalty
        def cumulative(value):
            v=np.maximum.accumulate(value[:,::-1],axis=1)[:,::-1]
            return (-np.diff(v,axis=1,prepend=1,append=0)*H).sum(axis=1,keepdims=True)
        E=(1+s/(2*x))/2 if d==3 else 1-arc(s/(2*x))/pi
        mx0=np.where(dx>0,2*d*a*(K-k)*P[1]**(d-1)*E,0)
        mz0=np.where(dz>0,d*a*(K-k)*Q[1]**(d-1),0)
        sx0=mx(0,(sx-k)/mx(K-k,1e-20))
        sz0=mx(0,(sz-k)/mx(K-k,1e-20))
        msum=mx0+mz0
        u=np.where(msum>=1/32768,mn(1,(dh+mx0*sx0+mz0*sz0)/mx(1e-20,msum)),0)
        u=mn(u,np.where(mx0>=1/32768,dh/mx(1e-20,mx0)+sx0,1.))
        u=mn(u,np.where(mz0>=1/32768,dh/mx(1e-20,mz0)+sz0,1.))
        over=slope*(mx0*mx(0,u-sx0)**2+mz0*mx(0,u-sz0)**2)/2
        F0=cumulative(top)
        F1=mn(F0,cumulative(base)+extra.sum(axis=1,keepdims=True))
        F2=mn(F1,cumulative(base-slope*u)+(extra+over).sum(axis=1,keepdims=True))
        vols=np.column_stack([F0,F1,F2])
        totals+=wt*((th-tl)*np.exp((1-np.euler_gamma)/d+2*(1-vols/rate))*rate**(-2-1/d)).sum(axis=0)
    for name,value in zip(('rotation_only','mean_loss','floor'),totals):
        delta=value-data[name]/data['denominator']
        print(f"{d}D {name:<14} float {value:.12f} difference {delta:+.9g}")
        if not -1e-8 < delta < 3e-6:
            raise ArithmeticError("check directed sum against floating estimate")

if __name__=="__main__":
    for d in (2,3):
        check(json.loads(Path(f'layer{d}.json').read_text()))
