"""Floating cross-check only. Independent of FLINT and pairs.py.
Only strip.py supplies directed floors.
"""
from math import acos,asin,atan2,cos,exp,expm1,fsum,log1p,pi,sin,sqrt
import json
from pathlib import Path

def angle(p,q,s):
    return acos(max(-1,min(1,(p*p+q*q-s*s)/(2*p*q))))

def wide(p,q,s):
    p,q=sorted([p,q])
    return asin(s/q) if q*q>p*p+s*s else angle(p,q,s)

def lens(d,x,y,s):
    if s>=x+y:return 0.
    if s<=abs(x-y):return min(x,y)**d
    if d==3:return (x+y-s)**2*(s*s+2*s*(x+y)-3*(x-y)**2)/(16*s)
    h=sqrt(max(0,(x+y+s)*(x+y-s)*(s+x-y)*(s+y-x)))
    return (x*x*atan2(h,s*s+x*x-y*y)+y*y*atan2(h,s*s+y*y-x*x)-h/2)/pi


def calculate(d,n,p,m,k,ny,nz,nr):
    a,B={2:(.85,.5),3:(.75,.32)}[d]
    cost={2:1/(3*pi),3:3/16}[d]
    cap=lambda t:t/pi if d==2 else sin(t/2)**2
    arg=lambda u:u*pi if d==2 else 2*asin(sqrt(u))
    def diff(t,w,q):return -expm1(-q*log1p(w/t))/(t**q)
    p0=3+1/d
    def val(x,X,Z0,Z1,hf,Hf):
        # Z is the fraction of the interval from U=1+x to U=1+a*x.
        u=1+x*(1-(1-a)*Z1)
        U=1+X*(1-(1-a)*Z0)
        r=lambda t,z,e:(1-t)-(1-a)*t*(1-z)*(1-e)/a
        rl,rh=r(X,Z0,hf),r(X,Z0,Hf)
        R=r(x,Z1,Hf)
        D=1
        h0=1+(u-1-X)/a
        H=U**d+2-lens(d,U,1,1)-lens(d,1,1,R)
        bins=[]
        T=1.
        for j in range(1,m+1):
            t=T
            T=1+X*(j/m)*(1+j/m)/(2*(1-a))
            if T<=u:continue
            vol=T**d-max(t,u)**d
            h=1+(t-1-X)/a
            low=cap(max(angle(1,t,h),angle(1,T,1)))
            w=(1-low)/k
            best=0.
            for l in range(k):
                dv=dw=max(1.,h)
                if l:
                    phi=arg(low+w*l)
                    dv=max(dv,sqrt(1+t*t-2*t*cos(phi)))
                    dw=max(dw,dv-R,sqrt(2*t*(1-cos(max(0,phi-angle(1,1,R))))))
                avail=h**d*(.5+cost*h/T-(wide(t,dv,1)+wide(dv,dw,R))/(2*pi))
                best=max(best,avail)
                bins.append((vol*w,H+best))
        keep=1-cap(angle(1,rl,D))
        bounds=[]
        for j in range(nz):
            polar=arg((1-keep)+j*keep/nz)
            dmin=max(1.,sqrt((1-R)**2+2*rl*(1-cos(polar))))
            bounds.append((dmin,wide(1,dmin,R)))
        cur=total=0.
        for j in range(ny+1):
            y=j*h0/ny
            delta=angle(1+y,1+y,R)
            zeta=wide(1,1+y,1)
            part=h0**d*(.5+cost*h0/U)-(delta+zeta)/(2*pi)*(h0**d-y**d)
            J=lens(d,h0,1,1+y)
            part2=h0**d-lens(d,h0,U,U)-J-min(J,(h0**d-y**d)*delta/(2*pi))
            W=max(0.,part,part2)
            if W<=0:continue
            m0=diff(H,W,p0)
            risk=fsum(load*diff(dz,W,p0+1) for load,dz in bins)
            price=m0*exp(-p0*risk/m0)
            if price<=cur:continue
            fractions=[]
            for dmin,sep in bounds:
                A,C=sorted([wide(1,u,1+y),wide(dmin,u,1+y)])
                fractions.append(max(0.,1-cap(C)-min(cap(A),max(0.,A+sep-C)/(2*pi))))
            total+=keep*fsum(fractions)*(price-cur)/nz
            cur=price
        avg=(rl+rh)/2 if d==2 else (rl*rl+rl*rh+rh*rh)/3
        return total*(1-a)**2/a*((X**3-x**3)/3)*(Z1-Z0)*(1-(Z1+Z0)/2)*u**(d-1)*avg*(Hf-hf)
    return (d+1)*(2*d+1)*fsum(val(B*i/n,B*(i+1)/n,j/p,(j+1)/p,h/nr,(h+1)/nr)
            for i in range(n) for j in range(p) for h in range(nr))

if __name__=='__main__':
    data=[json.loads(line) for line in Path(__file__).with_name('strip.log').read_text().splitlines()]
    if [v['d'] for v in data]!=[2,3]:raise ValueError('missing rows')
    for row in data:
        d=row['d']
        val=calculate(d,*row['grid'])
        target=row['layer_numerator']/row['denominator']
        if not abs(val-target)<5e-14:raise ArithmeticError((val,target))
        print(d,'floating approximation',format(val,'.17g'),'directed floor',format(target,'.17g'),'absolute discrepancy',format(abs(val-target),'.4g'))
