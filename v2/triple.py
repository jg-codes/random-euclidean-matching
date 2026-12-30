"""Directed integer bound on the whole odd-triple contribution with angular refinements.

Requires best.py (the arithmetic helpers). Use e.g.
python -B triple.py 2 85 75 88 48 3
python -B triple.py 3 75 66 100 54 3
"""
from math import isqrt
from fractions import Fraction
import json
import sys
from best import U,PL,PH,ceil,acoslo,cap,cubert,constants,grid,need
S = 10**22
PSI = 42278400

def check_log():
    # Lower bound for E log(X), X of gamma shape two and rate one.
    log2lo=sum(Fraction(2,(2*j+1)*3**(2*j+1)) for j in range(12))
    N=2048
    H=sum(Fraction(1,i) for i in range(1,N+1))
    need(1-H+11*log2lo+Fraction(1,2*(N+1))>Fraction(PSI,U))


def lens(x,z,s,d):
    # Return both bounds for normalized volume, scaled by U**d.
    if s>=x+z:return 0,0
    if s<=abs(x-z):
        v=min(x,z)**d
        return v,v
    if d==3:
        v=(x+z-s)**2*(s*s+2*s*(x+z)-3*(x-z)**2)//(16*s)
        return v,v+1
    a=(s*s+x*x-z*z)*U
    b=(s*s+z*z-x*x)*U
    w=(x*x*cap(ceil(a,2*s*x))+z*z*cap(ceil(b,2*s*z)))//U
    t=x*x+z*z-(x*x*cap(ceil(-a,2*s*x))+z*z*cap(ceil(-b,2*s*z)))//U
    return w,t

def angular3(A,C,D):
    # Return 4 U**2 times a lower bound for the unconditioned mass.
    base=max(0,A-D)*(U-C)
    if C>=U or D>=U or D<=-U:return base
    q=A*D
    r2=(U*U-A*A)*(U*U-D*D)
    p=C*U-q
    if p*p>=r2:return base
    root=isqrt(r2)
    # Downward division by sqrt(r2) times the second argument.
    def lower(n,m):
        return n//((root+(n>=0))*m)
    theta=(PH-acoslo(-lower(U*p,1)) if C*U+q>=0
           else acoslo(-lower(-U*p,1)))
    phi=PH-acoslo(-lower((U*U-q)*p-r2,U-C))
    psi=acoslo(-lower(-(U*U+q)*p-r2,U+C))
    z=isqrt(r2-p*p)
    v=(2*z*U-2*(C*U+q)*theta-(U-C)*abs(A-D)*phi+(U+C)*abs(A+D)*psi)
    return base+max(0,v//(2*PH))

def mean_tilt(r,d,steps=96):
    # Upper mean angle xzy in turns, conditional on the allowed directions.
    total=0
    for j in range(1,steps+1):
        lo=(2*U+r)*(j-1)//(2*steps)-U
        hi=ceil((2*U+r)*j,2*steps)-U
        g=(U*U-r*hi)//(1+isqrt(U*U+r*r-2*r*hi))
        ang=PH-acoslo(-g)
        if d==2:
            total+=ang*(PH-acoslo(-lo)-acoslo(hi))
        else:
            total+=ang
    scale=acoslo(-(r//2)) if d==2 else steps
    return min(ceil(r,6),ceil(total*U,2*PL*scale))

def run(d=3,a=75,c=66,n=24,m=18,q=3):
    need(d in (2,3) and 50<c<100 and 0<a<100 and n>=8 and m>=1 and q>=1)
    check_log()
    beta=2*d+1
    root=isqrt if d==2 else cubert

    def params(r,t,other,upper):
        # Shortest side r in units of the middle side. Prices scaled by 200 U.
        # The x price increases with r, the z price decreases.
        slack=max((200-2*c)*U-100*r,(100-a)*(U-r))
        x=100*r+max(0,200*t-slack)
        z=min((100+a)*U-a*other,2*c*U)+200*t
        div=ceil if upper else int.__floordiv__
        def pair(v,h):
            b=v-a*h                    # (2 m_i - a h_i) times 100 U
            C=max(U,div(v,100))
            B=max(C,min(div(v,200-2*c),div(b,100-a)))
            return v,b,C,B
        return pair(x,r),pair(z,U)

    def swept(k,v,b,C,B,upper):
        u=min(v+2*c*k,2*b+2*a*k)
        return min(B,max(C,ceil(u,200) if upper else u//200))

    def union(X,Z):
        # Conditional mean omitted overlap outside the x-ball.
        yl,yt=lens(X,X,r,d)
        zl,zt=lens(X,Z,U,d)
        H=ceil(2*X**d+Z**d-yl-zl,U**(d-1))
        M=0
        prev=X**d
        for shift,bottom,top in shells:
            R=X+shift
            yl,yh=lens(X,R,r,d)
            zl,zh=lens(Z,R,U,d)
            vol=R**d-prev
            if d==2:
                p=min(U//2,max(0,(yl-yt)*U//vol))
                w=min(U,max(0,(zl-zt)*U//vol))
                v=max(0,p+w-theta)
                value=v*v-max(0,abs(p-w)-theta)**2
            else:
                p=max(0,U-max(0,(yl-yt)*2*U//vol))
                w=max(-U,U-max(0,(zl-zt)*2*U//vol))
                value=angular3(c0,p,w)
            if top>bottom:M+=((X+top)**d-(X+bottom)**d)*value
            prev=R**d
            yt,zt=yh,zh
        return H-M//Mdiv

    def cell(t0,t):
        xl,zl=params(r0,t0,r,False)
        xu,zu=params(r,t,r0,True)
        start=max(r0,50*U//c)
        end=zu[3]
        zstart=max(U,ceil(zu[0],2*c))
        xstart=max(ceil(200*xu[2]-xl[0],2*c),ceil(100*xu[2]-xl[1],a))
        need(end>=start)
        H=[]
        data=[]
        last=None
        for i in range(m+1):
            k=start+(end-start)*i//m
            X=swept(k,*xu,True)
            Z=swept(k,*zu,True)
            if (X,Z)!=last:
                vol=union(X,Z)
                last=X,Z
            H.append(vol)
            if i==m: break
            K=start+(end-start)*(i+1)//m
            x=swept(k,*xl,False)
            z=swept(k,*zl,False)
            need(x<=X and z<=Z and z>=x>=U)
            # Upper angular costs for the two rotations, in turns.
            g1=U-ceil(r*r*U,2*x*x)
            if z*z>x*x+U*U:
                g2=isqrt(U*U*(z*z-U*U))//z
            else:
                g2=(z*z+x*x-U*U)*U//(2*z*x)
            c1=ceil((PH-acoslo(-g1))*U,2*PL)
            c2=ceil((PH-acoslo(-g2))*U,2*PL)
            # The smaller common caps about x,y can rotate freely at first.
            rx=min(sqrt2,k*U//X)
            rz=min(U,ceil(K*U,swept(K,*zl,False)))
            gain=min(c2,max(0,rx-rz)*U//(4*PH))
            alpha=U//2-c1-c2+d*gain//(d+1)
            if d==3:alpha+=3*rx*rx*(c1+c2-gain)//(40*U*U)
            lin=3*k*U//(16*Z) if d==3 else k*U*U//(3*PH*Z)
            need(0<alpha<=U//2)
            data.append((k,K,alpha,lin,k**d*(alpha+lin)//U**d))
        for i in range(m,0,-1):
            H[i-1]=min(H[i-1],H[i])
        need(H[0]>=U)
        # One approximate stationary-point step, used only to choose a rate.
        h0=2*d*H[0]//beta
        guess=H[0]+sum((H[i+1]-H[i])*h0**3*(h0-2*w)//(h0+w)**4
                       for i,(_,_,_,_,w) in enumerate(data))
        h=max(7*h0//10,2*d*guess//beta)
        factor_num=U*h**3
        def factor(w):
            return ceil(factor_num,(h+w)**3)
        F=H[0]*U
        benefit=0
        # Suffix maxima give nonincreasing upper bounds on the factors.
        current=0
        for i in range(m-1,-1,-1):
            k,K,alpha,lin,w=data[i]
            current=max(current,factor(w))
            F+=(H[i+1]-H[i])*current
            # Additional exposed directions when y is active and angle yxz
            # is at least a right angle. This part is disjoint from z.
            kl=max(k,xstart)
            ku=min(K,xl[3])
            if ku>kl:
                u=swept(kl,*xl,False)
                um=swept(ku,*xu,True)
                Z=swept(ku,*zu,True)
                mass=((u+min(a,c)*(ku-kl)//100)**d-u**d)//U**(d-1)
                L2=U*U+r0*r0
                cos_num=(u*u+L2-Z*Z)*U
                g=min(r0*U//(2*um),cos_num//(2*u*(isqrt(L2)+(cos_num>=0))))
                if g>-U:
                    base=U-ytilt
                    if d==2:base-=ceil((PH-acoslo(-g))*U,PL)
                    else:base-=ceil(U-g,2)
                    ratio=min(U,ceil(ku*U,swept(ku,*xl,False)))
                    prev=current
                    saving=0
                    for j in (2,3,4):
                        cost=ceil(j*ratio,12) if d==2 else ceil(j*ratio*PH,24*U)
                        free=base-cost
                        if free<=0:break
                        density=alpha+lin+(U//2-alpha)*j**d//4**d
                        top=min(prev,factor(k**d*density//U**d))
                        saving+=free*(prev-top)
                        prev=top
                    benefit+=mass*saving*right_prob//U
            # A common part of the interval on which z is active.
            kl=max(k,zstart)
            ku=min(K,zl[3])
            if ku<=kl:continue
            u=swept(kl,*zl,False)
            X=swept(ku,*xu,True)
            slope=min(a,c)
            if a>=c and 2*(a-c)*ku<=2*a*U-zu[0]: slope=a
            mass=((u+slope*(ku-kl)//100)**d-u**d)//U**(d-1)
            clear=u>=X+U+r
            if u*u>X*X+(U+r)**2:
                g=(u*u+(U+r)**2-X*X)*U//(2*u*(U+r))
            elif u*u>X*X+U*U:
                g=isqrt(U*U*(u*u-X*X))//u
            else:
                g=(u*u+U*U-X*X)//(2*u)
            g=max(0,min(U,g))  # The actual Z is at least the actual X.
            tilt=0 if u>=X+U else ztilt
            base=U-tilt
            if d==2:
                base-=ceil((PH-acoslo(-g))*U,PL)
            else:
                sn=isqrt(U*U-g*g)+1
            free0=U if clear else max(0,base if d==2 else base-ceil(U-g,2))
            prev=current
            saving=0
            ratio=min(U,ceil(ku*U,swept(ku,*zl,False)))
            for j in (2,3,4,5,6):
                a0=ceil(j*ratio,6)
                if clear:free=U
                elif d==2:
                    free=base-ceil(a0,3)
                else:
                    # Cosine of the common cap angle plus 2 asin(a0/2).
                    co=U-ceil(a0*a0,2*U)
                    si=isqrt(U*U-co*co)+1
                    free=base-ceil(U-(g*co-sn*si)//U,2)
                if free<=0:break
                density=alpha+lin+(U//2-alpha)*j**d//6**d
                if d==2:
                    density=max(density,(U//2+lin)*(6*PH+3*j*U)//(12*PH))
                top=min(prev,factor(k**d*density//U**d))
                saving+=free*(prev-top)
                prev=top
            # Radial gain from convexity of the dth power at the midpoint.
            numrad=3*(alpha+lin)*((kl+ku)**d-(2*k)**d)
            denrad=2**d*(h*U**d+(alpha+lin)*(3*K**d-2*k**d))
            need(0<=numrad<=denrad and saving<=current*free0)
            benefit+=mass*(saving+(current*free0-saving)*numrad//denrad)
        F-=benefit//U
        need(F>0)
        # F/U^2 upper bounds the effective volume. Exponential via e^x>=1+x.
        v=max(0,S+((PSI*h+2*d*(h*U-F))*S)//(d*U*h*65536))
        for _ in range(16):
            v=v*v//S
        return v*root(S**d*U**beta//h**beta)//S

    pref=isqrt(U**3//PH) if d==2 else cubert(3*U**4//(4*PH))
    sqrt2=isqrt(2*U*U)
    rr=list(grid([(0,1000,3*n)],1))
    tt=list(grid([(0,100,n),(100,300,n),(300,750,2*n//3),
                  (750,1500,n//3),(1500,4000,n//4),(4000,16000,n//8)],1))
    total=0
    for r0,r in rr:
        # Shell endpoints use fractions shift/r of the short side.
        knots=[r*j//q for j in range(q+1)]
        shells=[(j,ceil(r0*i,r),r0*j//r) for i,j in zip(knots,knots[1:]) if j>i]
        c0=r0//2
        ztilt=mean_tilt(r,d)
        ycos=r0*U//(1+isqrt(U*U+r0*r0))
        ytilt=ceil((PH-acoslo(-ycos))*U,2*PL)
        right_prob=(PL*U//(2*(PH-acoslo(ceil(r,2)))) if d==2 else 2*U*U//(2*U+r))
        if d==3:
            Mdiv=2*U**3*(U+ceil(r,2))
            weight=pref*(8*U*(r**3-r0**3)+3*(r**4-r0**4))
            div=16*U**5
        else:
            theta_lo=acoslo(ceil(r,2))*U//PH
            theta_hi=PH-acoslo(-c0)
            theta=ceil(theta_hi*U,PL)
            Mdiv=4*U**2*(U-theta_lo)
            weight=pref*(PL-theta_hi)*(r*r-r0*r0)
            div=PH*U**3
        inner=0
        for t0,t in tt:
            inner+=cell(t0,t)*(t-t0)
        total+=weight*inner//div
    return dict(d=d,a=a,c=c,n=n,m=m,q=q,cells=len(rr)*len(tt),floor=total*10**17//(S*U),denominator=10**17)

if __name__=='__main__':
    constants()
    print(json.dumps(run(*map(int,sys.argv[1:]))))
