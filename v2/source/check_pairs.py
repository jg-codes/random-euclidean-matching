"""Diagnostic only. A floating-point vectorized replay independent of pairs.py."""
import numpy as np
from math import pi
import sys

def calc(d, an, bn, n, p, m, k, ny, nz, ng, case):
    a,B=an/100,bn/100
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

    g=1 if case else ng
    j=np.linspace(0,1,2*p+1)
    knots=np.r_[np.linspace(0,1-a,p+1)[:-1],1-a+a*j*(1+j)/2]
    z,Z=np.repeat(knots[:-1],g),np.repeat(knots[1:],g)
    mid=(z+Z)/2
    v=mid/(1-a)
    jac=(Z-z)*(np.minimum(1-a,mid)/a if case else np.minimum(1-mid,1-a+(2*a-1)*v)/(1-a))
    if case==2:jac*=a
    j=np.tile(np.arange(g),3*p)
    total=0.
    for i in range(n):
        x,X=B*i/n,B*(i+1)/n
        b=1-X/a
        if case==0:
            s=1+z*x/(1-a)
            S=1+Z*X/(1-a)
            l,L=s,S
            def ends(x,z):
                t=x*z/(1-a)
                return 1+(t-x)/a,1+np.minimum(t,2*t-x)
            h,r0=np.minimum(ends(x,z),ends(X,z))
            H,r1=np.maximum(ends(x,Z),ends(X,Z))
            lo=h+(r0-h)*j/g
            hi=h+(r0-h)*(j+1)/g
            R=H+(r1-H)*(j+1)/g
            frac=1-cap(ac(lo/(2*S)))
        else:
            s=S=np.ones_like(z)
            l=1-X*(1-z)/a
            L=1-x*(1-Z)/a
            lo=np.ones_like(z)*b
            hi=np.minimum(1-X,l)
            R=np.minimum(1-x,L)
            frac=1-cap(angle(1,b,1+X*np.minimum(Z,1-a)))
            if case==2:l,L=1+x*(1-Z),1+X*(1-z)
        avg=(lo+hi)/2 if d==2 else (lo**2+lo*hi+hi**2)/3
        norm=jac*(X**3-x**3)/(3*a*g)*avg*l**(d-1)
        if case==2:U=L
        else:U=np.ones_like(z)
        q=np.ones_like(l) if case==2 else l
        Q=np.ones_like(L) if case==2 else L
        H=U**d+2*Q**d-lens(U,Q,S)-lens(Q,Q,R)
        if not case:
            delta=2*clip((s**d-R**d)*(1-cap(ac(lo/(2*s))))-lens(1,s,s)+lens(1,R,s))*(s>R)
            F=b**d*clip(1/3-angmax(1,lo,S)/(2*pi)+c*b/np.maximum(1,R))

        # Exposure profile for the mutual neighbor.
        polar=inv(1-frac[:,None]*np.linspace(1,0,nz+1))
        M=np.maximum(s[:,None],np.sqrt(clip(s-R)[:,None]**2+2*(s*lo)[:,None]*(1-np.cos(polar[:,:-1]))))
        def exposure(y):
            if case==1:
                f=ac(lo/(2*L))[:,None]
                ae=angmax(1,l,1+y)[:,None]
                aw=angmax(M,l[:,None],1+y[:,None])
                u=clip(1-union(f,ae,polar[:,1:]))+clip(1-union(f,aw,angmax(M,lo[:,None],1)))
            else:
                radius=1+y if case==2 else R+y
                tag=l if case==2 else 1+s*0
                u=clip(1-union(angmax(s,tag,radius)[:,None],
                          angmax(M,tag[:,None],radius[:,None]),angmax(s[:,None],M,R[:,None])))
            return frac*np.mean(u,axis=1)

        # Precompute the competitor shells and polar bins.
        tau=np.linspace(0,1,m+1)
        tr=1+X*tau*(1+tau)/(2*(1-a))
        t=tr[None,:-1]
        T=tr[None,1:]
        vol=clip(T**d-np.maximum(t,l[:,None] if case==2 else 1)**d)
        h=b+(t-1)/a
        beta=angle(1,t,h)
        if case:
            psi=np.maximum(beta,angle(1,T,q[:,None]))
        else:
            psi=np.maximum(ac(T/(2*s[:,None])),np.minimum(angle(s[:,None],t,h),angle(S[:,None],t,h)))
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
            if case:mass=vol[:,:,None]*gap[:,:,None]
            else:
                e=angle(1,S,R+y)[:,None]
                if d==2:
                    u=1-np.minimum((beta+psi)/pi,(np.maximum(abs(beta-psi),e)+beta+psi)/(2*pi))
                else:
                    u=1-np.maximum(np.maximum(cap(beta),cap(psi)),(cap(beta)+cap(psi))*(1-clip(1-e/(beta+psi))/2))
                mass=vol[:,:,None]*np.minimum(clip(u[:,:,None]-gap[:,:,None]*np.arange(k)),gap[:,:,None])
            risk=np.sum(mass*diff(H[:,None,None]+residual,W[:,None,None],P+1),axis=(1,2))
            if not case:risk-=delta*(diff(H,W,P+1)-diff(H+F,W,P+1))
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
    spec=tuple(map(int,sys.argv[1:]))
    for q in range(3):print(q,calc(*spec,q),flush=True)
