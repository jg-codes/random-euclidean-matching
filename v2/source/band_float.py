"""Numerical cross-check of the two extra 3D pair-band terms.
Adapted from the separate array implementation check_pairs.py.
For the default grid with one eta cell. No directed guarantee."""
import numpy as np
from math import pi
import re
from pathlib import Path

def calc(case, n=20, p=7, m=24, k=3, ny=5):
    d,a,B=3,.75,.32
    clip=lambda x:np.maximum(0.,x)
    ac=lambda x:np.arccos(np.clip(x,-1,1))
    cap=lambda x:x/pi if d==2 else (1-np.cos(x))/2
    inv=lambda x:pi*x if d==2 else ac(1-2*x)
    def angle(x,y,z):
        return ac((x*x+y*y-z*z)/(2*x*y))
    def angmax(x,y,z):
        p,q=np.maximum(x,y),np.minimum(x,y)
        return np.where(p*p>q*q+z*z,ac(np.sqrt(clip(1-(z/p)**2))),angle(x,y,z))
    def union(a,b,c):
        cost=clip(c-abs(a-b))/(2*pi)
        return np.minimum(cap(a)+cap(b),np.maximum(cap(a),cap(b))+cost)
    def lens(x,y,z):
        if d==2:
            u=angle(x,z,y)
            v=angle(y,z,x)
            raw=(x*x*u+y*y*v-x*z*np.sin(u))/pi
            return np.where(z>=x+y-1e-13,0,np.where(z<=abs(x-y)+1e-13,np.minimum(x,y)**2,raw))
        value=(x+y-z)**2*(z*z+2*z*(x+y)-3*(x-y)**2)/(16*z)
        return np.where(z>=x+y,0,np.where(z<=abs(x-y),np.minimum(x,y)**3,value))
    c=1/(3*pi) if d==2 else 3/16
    P=3+1/d
    def diff(t,w,p):return t**(-p)*(-np.expm1(-p*np.log1p(w/t)))

    t=np.arange(2*p+1)
    knots=np.r_[np.linspace(0,1-a,p+1)[:-1],1-a+a*t*(t+2*p)/(8*p*p)]
    z,Z=knots[:-1],knots[1:]
    jac=(Z-z)*np.minimum(1-a,(Z+z)/2)/(a if case==1 else 1)
    total=0.
    for i in range(n):
        x,X=B*i/n,B*(i+1)/n
        b=1-X/a
        s=S=np.ones_like(z)
        l,L=1-X*(1-z)/a,1-x*(1-Z)/a
        lo=np.ones_like(z)*b
        hi=np.minimum(1-X,l)
        R=np.minimum(1-x,L)
        D=1+X*np.minimum(Z,1-a)
        if case==2:l,L=1+x*(1-Z),1+X*(1-z)
        # Exact two-node Gauss integration of the cubic in eta.
        eta=np.array([.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)])[:,None]
        r=lo+eta*(hi-lo)
        charge=1+eta*x*np.minimum(z,1-a)
        avg=np.mean(r*(charge**2-1)/4,axis=0)
        norm=jac*(X**3-x**3)/(3*a)*avg*l**2
        if case==2:U=L
        else:U=np.ones_like(z)
        q=np.ones_like(l) if case==2 else l
        Q=np.ones_like(L) if case==2 else L
        H=U**d+2*Q**d-lens(U,Q,S)-lens(Q,Q,R)
        def exposure(y):
            w=angmax(1,l,1+y)
            if case==1:
                f=ac(lo/(2*L))
                return clip(1-union(f,w,angle(1,lo,D)))+clip(1-union(f,w,angmax(1,lo,1)))
            return clip(1-union(w,w,angmax(1,1,R)))

        # Precompute the competitor shells and polar bins.
        tau=np.linspace(0,1,m+1)
        tr=1+X*tau*(1+tau)/(2*(1-a))
        t=tr[None,:-1]
        T=tr[None,1:]
        vol=clip(T**d-np.maximum(t,l[:,None] if case==2 else 1)**d)
        h=b+(t-1)/a
        beta=angle(1,t,h)
        psi=np.maximum(beta,angle(1,T,q[:,None]))
        gap=(1-cap(psi))/k
        phi=inv(1-gap[:,:,None]*np.arange(k,0,-1))
        phi[:,:,0]=0
        phi2=clip(phi-angle(s,s,R)[:,None,None])
        v1=np.sqrt(np.maximum(clip(s[:,None]-T),clip(t-S[:,None]))[:,:,None]**2+
                   2*(s[:,None]*t)[:,:,None]*(1-np.cos(phi)))
        v2=np.sqrt(clip(s[:,None]-T)[:,:,None]**2+2*(s[:,None]*t)[:,:,None]*(1-np.cos(phi2)))
        v1[:,:,0]=v2[:,:,0]=0
        v0=np.maximum(h,q[:,None])[:,:,None]
        v1=np.maximum(v1,v0)
        v2=np.maximum(np.maximum(v2,v0),v1-R[:,None,None])
        a0=angmax(t[:,:,None],v1,S[:,None,None])
        b0=angmax(v1,v2,R[:,None,None])
        residual=h[:,:,None]**d*clip(.5-(a0+b0)/(2*pi)+(c*h/np.maximum(T,Q[:,None]))[:,:,None])
        residual=np.maximum.accumulate(residual,axis=2)
        def value(y,W):
            mass=vol[:,:,None]*gap[:,:,None]
            risk=np.sum(mass*diff(H[:,None,None]+residual,W[:,None,None],P+1),axis=(1,2))
            mean=diff(H,W,P)
            return mean*np.exp(-P*risk/mean)
        def witness(y):
            if case==1:
                small=np.minimum(l,np.maximum(b,(a*b+y)/(1+a)))
                K=np.maximum(l,np.minimum(np.minimum((1+a)*l-a*R,(1+B)*l),1.4*l))
                large=np.minimum(K,b+y/a)
                e=angmax(1+y,l,1)
                f=angle(l,l,R)
                w=np.minimum(y,small)
                def size(t,M):
                    J=lens(t,L,L)
                    v=t**d-lens(t,M,1+y)-J-np.minimum(J,t**d*f/(2*pi))
                    z=t**d*(.5-f/(2*pi))-e*(t**d-w**d)/(2*pi)+c*(w**(d+1)/L+(t**(d+1)-w**(d+1))/M)
                    return np.maximum(v,z)
                return clip(np.maximum(size(small,1),size(large,1+a*(large-b))))
            t=b+(l-1)/a if case==2 else b
            pair=1 if case==2 else R
            e=angmax(1,pair+y,S)
            f=angle(pair+y,pair+y,R)
            J=lens(t,pair,pair+y)
            v=t**d-lens(t,U,U)-J-np.minimum(J,(t**d-y**d)*f/(2*pi))
            z=t**d/2-(e+f)*(t**d-y**d)/(2*pi)+c*(y**(d+1)/U+(t**(d+1)-y**(d+1))/np.maximum(U,pair))
            return clip(np.maximum(v,z))
        Y=b+(l-1)/a if case==2 else b+z*0
        levels=[j*Y/ny for j in range(ny+1)]
        if case==1:levels += [b+(1+a)*(l-b)*p for p in [.5,1]]
        prev=0.
        for y in levels:
            cur=value(y,witness(y))
            total+=np.sum(norm*exposure(y)*clip(cur-prev))
            prev=np.maximum(cur,prev)
    return total*(d+1)*(2*d+1)

if __name__=="__main__":
    log=Path(__file__).with_name("band.log").read_text()
    if "grid [20, 7, 24, 3, 5, 1]" not in log:raise ArithmeticError("grid")
    nums=re.findall(r"^kind (\d+) lower (\d+) / 100000000000000000 ",log,re.M)
    if [q for q,_ in nums]!=["1","2"]:raise ArithmeticError("rows")
    for q,num in nums:
        v=calc(int(q))
        delta=v-int(num)/1e17
        print("kind",q,"float",v,"delta",delta)
        if abs(delta)>5e-16:raise ArithmeticError("mismatch")
