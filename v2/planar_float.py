"""Small independent floating cross-check of the planar lower sum.
This checks the formulas without the C++ tables, arithmetic or executable.
No interval guarantee. Runs in a few seconds with only the Python stdlib.
"""
from math import sqrt,pi,cos,acos,exp,fsum
from bisect import bisect_right
from pathlib import Path
import re,sys
A,B=.85,.5
INV=1/(2*pi)
CUR=1/(3*pi)
P=3.5

def cuts(x,y,n):
    return [x+(y-x)*j/n for j in range(n+1)]

def parts(knots):
    return zip(knots,knots[1:])

def pos(x):
    return max(0.,x)

def arc(x):
    return acos(max(-1.,min(1.,x)))

def ang(x,y,z):
    return arc((x*x+y*y-z*z)/(2*x*y))

def upper(x,y,z):
    x,y=sorted((x,y))
    if z*z<y*y-x*x:
        return arc(sqrt(1-(z/y)**2))
    return ang(x,y,z)

def bounded(x,y,Y,z):
    return max(ang(x,t,z) for t in (y,Y,max(y,min(Y,sqrt(pos(x*x-z*z))))))

def low(x,X,y,Y,z):
    return min(ang(s,t,z) for s in (x,X) for t in (y,Y))

def lens(x,y,d):
    if d>=x+y:return 0.
    if d<=abs(x-y):return min(x,y)**2
    p=(x+y+d)/2.
    return (x*x*ang(x,d,y)+y*y*ang(y,d,x)-2*sqrt(pos(p*(p-x)*(p-y)*(p-d))))/pi

def clean(u,v,w):
    # First arc [-u,u]. Intersect its complement [u,2pi-u]
    # with all translates of the second arc.
    return pos(2*pi-2*u-sum(pos(min(2*pi-u,w+2*j*pi+v)-max(u,w+2*j*pi-v)) for j in (-1,0,1)))*INV

def chord(knots,scores,w):
    i=bisect_right(knots,w)-1
    if i>=len(scores)-1:return scores[-1]
    return (scores[i]*(knots[i+1]-w)+scores[i+1]*(w-knots[i]))/(knots[i+1]-knots[i])

def cell(kind,far,x,X,s,S,l,L,r,R,q,Q,m,nk,ny,nz,nn):
    u,U=1,1
    if kind==2:
        u,U=l,L
        l,L=1,1
    b=1-X/A
    core=U*U+2*L*L-lens(U,L,S)-lens(L,L,R)
    extra=[]
    H=core
    if kind==0 and far:
        H=core=1+R*R+Q*Q-lens(1,R,S)-lens(R,Q,R)
    if kind==0 and not far:
        knots=cuts(b,S,nn)
        heights=[];areas=[]
        for k in knots:
            p=max(R,k)
            t=1+A*(k-b)
            delta=min(t*t-1,2*(S*S-p*p)*upper(s,p,t)/pi)
            heights.append(1+2*p*p-lens(1,p,S)-lens(p,p,R)+delta)
            sep=upper(max(1,1+A*(k-1)+x),max(r,k),S)+ang(1,1,min(1,R/k))
            areas.append(k*k*pos(.5-sep*INV+CUR*k/max(t,p)))
        hts=[min(heights[j:]) for j in range(len(heights))]
        H=(3*hts[0]+hts[-1])/4
        core=hts[0]
        extra=[(hts[j+1]-hts[j],max(areas[:j+1])) for j in range(nn)]
    exterior_radius=Q if far else 0
    if not far:
        q,Q=l,L
    else:
        Q=R
    outer=[1+X/(1-A)*j*(m+j)/(2*m*m) for j in range(m+1)]
    groups=4 if kind==0 else 1
    beta0=max(ang(t,q,1 if kind==2 else R) for t in (s,S) for q in (u,U))
    losses=[[] for _ in range(groups)]
    for t,T in parts(outer):
        if T<=u:continue
        radial=T*T-max(t,u)**2
        h=b+(t-1)/A
        beta=ang(1,t,h)
        if kind==0:
            psi=max(min(ang(s,t,h),ang(S,t,h)),low(s,S,t,T,r) if far else arc(T/(2*s)))
        else:
            psi=max(beta,ang(1,T,l))
        size=1-psi/pi
        span=[clean(beta,psi,beta0+(pi-beta0)*j/groups) if not kind else size for j in range(groups)]
        V=0.
        for j in range(nk):
            z=size*j/nk
            d0=max(q,h)
            mass=z+low(s,S,t,T,d0)/pi
            F=max(mass/2,mass-ang(s,s,R)*INV)
            c=cos(pi*min(1,F))
            p=max(t,s)
            d1=max(min(t,s),p*c)
            d=max(d0,sqrt(pos(p*p+d1*d1-2*p*d1*c)))
            M=max(T,Q);D=max(Q,d)
            g=min(h,pos(d-Q))
            b0=h*h*(.5+CUR*h/T)
            cost=lens(h,Q,D)
            sep0=upper(t,d,S)
            sep1=ang(d,d,R)
            save=pos((D*D-Q*Q)/(2*h*D)-h/2*pos(1/M-1/D))
            V=max(V,b0-cost-min(cost,(h*h-g*g)*sep1*INV),b0-(h*h-g*g)*pos(sep0+sep1-save)*INV-CUR*(h**3-g**3)*(1/T-1/M))
            if d>=h+Q:V=max(V,b0)
            for z0,area in zip(losses,span):
                if z<area:z0.append((radial*min(area-z,size/nk),V))
    search=b+(u-1)/A
    knots=[(j/24)**2 for j in range(25)] if kind==1 else cuts(0,search**2*(.5+CUR*search),9)
    blocks=[]
    for group in losses:
        records=extra+group
        scores=[0.]
        for W in knots[1:]:
            norm=H**-P-(H+W)**-P
            cost=fsum(dx*((H+v)**(-P-1)-(H+v+W)**(-P-1)) for dx,v in records+[(core-H,0.)])
            scores.append(max(scores[-1],norm*exp(min(1,-P*cost/norm))))
        blocks.append(scores)
    if kind==1:
        alpha=arc(r/(2*L))
        ys=sorted(cuts(0,b,ny)+cuts(b,b+(1+A)*(l-b),3)[1:]+[A*(L-b)])
        result=0.
        for lo,hi in parts(cuts(alpha,pi,nz)):
            d=max(l,min(sqrt(max(0,l*l+t*t-2*l*t*cos(lo))) for t in [r,R,max(r,min(R,l*cos(lo)))]))
            sep=upper(l,d,R)
            prev=0.
            for y in ys:
                p=min(l,max(b,(A*b+y)/(1+A)))
                K=max(l,min(2*l-R,1.4*l))
                z=min(K,b+y/A)
                j=min(y,p)
                rate=upper(1+y,l,1)
                def ring(k):
                    return lens(b,1,1+y)+fsum(lens(t1,1+A*(t1-b),1+y)-lens(t0,1+A*(t1-b),1+y) for t0,t1 in parts(cuts(b,k,5)))
                def loss(k):
                    return lens(k,L,L)+min(lens(k,L,max(L,d)),sep*k*k*INV)
                def rotate(k,M):
                    return k*k*(.5-sep*INV)-rate*(k*k-j*j)*INV+CUR*(j**3/L+(k**3-j**3)/M)
                W=max(0.,p*p-loss(p)-lens(p,1,1+y),z*z-loss(z)-ring(z),rotate(p,1),rotate(z,1+A*(z-b)))
                if b+y/A>=L:W=max(W,K*K-loss(K)-ring(K))
                cur=chord(knots,blocks[0],W)
                if cur<=prev:continue
                first=clean(ang(1,r,1),ang(1,l,1+y),hi)
                second=clean(ang(1,r,1),ang(1,d,1+y),bounded(d,r,R,L))
                result+=(cur-prev)*(first+second)*(hi-lo)/pi
                prev=cur
        return result
    radius=1 if kind==2 else R
    other=exterior_radius if far else radius
    arcw=arc(r/(2*S)) if not kind else ang(1,r,1)
    result=0.
    for i,(lo,hi) in enumerate(parts(cuts(beta0,pi,nz))):
        d=max(radius,sqrt(pos(max(0,s-U,u-S)**2+2*s*u*(1-cos(lo)))))
        theta=bounded(d,s,S,U) if d>=s else upper(s,d,U)
        prev=0.
        for y in cuts(0,search,ny):
            k=search
            g=min(k,pos(d-radius),y)
            alpha=upper(u,d,S)
            delta=upper(d,other+y,R)
            rot=k*k/2-(alpha+delta)*(k*k-g*g)*INV+CUR*(g**3/U+(k**3-g**3)/max(U,radius))
            area=lens(k,radius,radius+g)
            W=max(0.,rot,k*k-lens(k,U,U)-min(lens(k,radius,d)+lens(k,other,other+y),area+min(area,delta*(k*k-g*g)*INV)))
            cur=chord(knots,blocks[i*groups//nz],W)
            if cur<=prev:continue
            ifree=clean(arcw,bounded(d,r,R,other+y),theta)
            result+=(cur-prev)*ifree*(hi-lo)/pi
            prev=cur
    return result

def run(kind,n,p,m,nk,ny,nz,ng,nj,nn):
    bins=nj if kind else ng
    grid=cuts(0,1-A,p)+[1-A+A*j*(j+2*p)/(8*p*p) for j in range(1,2*p+1)]
    total=0.
    for x,X in parts(cuts(0,B,n)):
        for idx,(z,Z) in enumerate(parts(grid)):
            mid=(z+Z)/2
            far=kind==0 and idx>=p
            s=S=1.
            def boundaries(x,z):
                b=1-x/A
                if kind:
                    l=1-x*(1-z)/A
                    return b,min(1-x,l)
                s=1+x*z/(1-A)
                return b+(s-1)/A,min(s,2*s-1-x)
            boxes=[boundaries(a,t) for a in (x,X) for t in (z,Z)]
            bot,top=[min(f) for f in zip(*boxes)]
            hi0,hi1=[max(f) for f in zip(*boxes)]
            if kind:
                l,L=1-X*(1-z)/A,1-x*(1-Z)/A
                Jac=min(mid,1-A)/(A if kind==1 else 1)
                if kind==2:l,L=1+x*(1-Z),1+X*(1-z)
            else:
                s=l=1+x*z/(1-A);S=L=1+X*Z/(1-A)
                Jac=min(1-mid,1-A+(2*A-1)*mid/(1-A))/(1-A)
            for f,F in parts(cuts(0,1,bins)):
                r,hi=bot+f*(top-bot),bot+F*(top-bot)
                R=hi0+F*(hi1-hi0)
                q,Q=r,R
                if far:
                    vals=[1+a*(1-2*(1-b)*(1-c)/A) for a in (x,X) for b in (f,F) for c in (z,Z)]
                    q,Q=min(vals),min(R,max(vals))
                sc=cell(kind,far,x,X,s,S,l,L,r,R,q,Q,m,nk,ny,nz,nn)
                total+=15*(X**3-x**3)/(3*A)*(Z-z)*Jac*l*(r+hi)/2*(F-f)*sc
    return total

if __name__=="__main__":
    grid=(9,3,12,4,5,8,3,2,6)
    logged=Path(__file__).with_name('small.log').read_text()
    raw=re.findall(r'^kind (\d+) lower (\d+) / 100000000000000000 cpu ',logged,re.M)
    if [k for k,_ in raw]!=list('012'):raise ArithmeticError('small.log')
    for key,v in raw:
        value=run(int(key),*grid)
        lower=int(v)/1e17
        print('kind',key,'directed',lower,'float',value,'relative excess',value/lower-1,flush=True)
        if not lower<=value<=lower*1.004:raise ArithmeticError('small-grid mismatch')
