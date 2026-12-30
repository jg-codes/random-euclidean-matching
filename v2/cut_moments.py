"""Directed planar cut bound via angular chords and weighted convexity."""
from flint import arb as A, arb_series as S, ctx
import sys
ctx.prec=96
ctx.cap=5
PI=A.pi()
U=10**18
def low(x):
    return int((U*x).lower().floor().fmpz())

def area(s,w):
    # radius s-w centred at distance s outside the unit disc, units pi
    h=s-w
    c=w+(1-w*w)/(2*s)
    k=1-(1-w*w)/(2*s*h)
    def cap(z):
        return (z.acos()-z*(1-z*z).sqrt())/PI
    return h*h*(1-cap(k))-cap(c)

def moments(a,x,r):
    l=x/(1-a)
    b=1-x/a
    s=1+l*r
    w=x*(1-r)/a
    v=w*(2*s-w)
    Q=1+area(1,x/a)+area(s,w)
    f=l*Q**(-A(7)/2)
    g=f*b
    z=g*s
    L=g*(1+v)/2
    return [s*f*Q,z,z*b,z*b*b,L,g*b,g*b*b,L*b]

def average(a,x,X,r,R):
    # Tensor Simpson enclosure of smooth moment averages
    h=X-x
    k=R-r
    q=A((x+X)/2,h/2)
    j=A((r+R)/2,k/2)
    try:
        fx=moments(a,S([q,1]),j)
        fr=moments(a,q,S([j,1]))
    except (ValueError, ZeroDivisionError):
        return None
    err=[(u[4].abs_upper()*h**4+v[4].abs_upper()*k**4)/120
         for u,v in zip(fx,fr)]
    if not all(t.is_finite() for t in err): return None
    acc=[A(0) for _ in err]
    for y,p in ((x,1),((x+X)/2,4),(X,1)):
        for t,w in ((r,1),((r+R)/2,4),(R,1)):
            for i,f in enumerate(moments(a,y,t)):
                acc[i]+=p*w*f
    return [A(t/36,e.abs_upper()) for t,e in zip(acc,err)]

def cosineD(b,z):
    t=1+b*z
    return (1+t*t-b*b)/(2*t)

def chord(lo,hi):
    # exact dyadic endpoints
    l=max(A(0),lo.lower())
    h=min(A(1),hi.upper())
    if not A(0)<=l<=h<=A(1):raise ArithmeticError((lo,hi))
    if l==h:return h,h.acos(),A(0)
    return l,l.acos(),(h.acos()-l.acos())/(h-l)

def witness(b,B,m):
    rows=[]
    for i in range(m):
        z=1-A((m-i)**2)/(m*m)
        Z=1-A((m-i-1)**2)/(m*m)
        u=(z+Z)/2
        q=(z*z+z*Z+Z*Z)/3
        d0=cosineD(B,z)
        d1=cosineD(b,Z)
        ch=chord(d0,d1)
        rows.append((z,Z,Z-z,u,q,ch,min(A(1),d1.upper()).acos()))
    return rows

def gu(s,v,t):
    return (t*t+v)/(2*s*t)

def data(a,s,b):
    h=b+(s-1)/a
    return s*s-h*h

def coefficients(a,s,S,b,B,rows,avg):
    v=data(a,s,b)
    V=data(a,S,B)
    # upper bound on gamma-alpha over t >= 1
    tstar=V.max(0).sqrt()
    maxv=(1-a+a*(1-b))**2/(1-a*a)
    alpha0=gu(s,v,1)
    excess=(maxv.sqrt()-1).max(0)**2/(2*s*(1-alpha0**2).sqrt())
    H,z0,z1,z2,L,g1,g2,L1=avg
    parts=[]
    for z,Z,d,u,q,ch,dmin in rows:
        m=z0+z1*u
        if not m>0:continue
        cd=1+z2*(q-1)/(2*m)
        cg=(L+g1*u+g2*q/2)/m
        ca=(L+L1*u)/m
        if not ca.abs_upper()<1: continue
        tl=1+b*z
        tr=1+b*Z
        topt=tstar.max(1+B*z).min(1+B*Z)
        c0=gu(S,V,topt)
        c1=gu(s,v,tl).max(gu(s,v,tr))
        l,al,dl=ch
        h,ah,dh=chord(c0,c1)
        D=al+dl*(cd-l)
        G=ah+dh*(cg-h)
        p=D+G-ca.acos()-(excess-dmin).max(0)
        if p>0:
            parts.append((low(p),low(m*d)))
    return parts

def integral(parts,H,K):
    if not parts:return A(0)
    parts.sort(reverse=True)
    parts.append((0,0))
    sums=[0]*(K+1)
    mass=height=0
    for i,(p,w) in enumerate(parts[:-1]):
        mass+=w
        width=p-parts[i+1][0]
        if width==0:continue
        new=height+width*mass
        q=powr=1
        for k in range(1,K+1):
            powr*=height
            q=q*new+powr
            sums[k]+=width*q
        height=new
    avg=H.upper()
    total=A(0)
    factor=avg/U
    for k in range(1,K+1):
        factor*=A(2*k+3)/(2*k*PI*avg*U*U)
        total+=factor*sums[k]/(k+1)
    return total

def compute(an,bn,n=80,p=80,m=64,K=6):
    a,B=A(an)/100,A(bn)/100
    if not(0<B<a<1 and min(n,p,m,K)>0):
        raise ArithmeticError("invalid input")
    total=A(0)
    skip=0
    for i in range(n):
        x=B*i/n
        X=B*(i+1)/n
        b=1-X/a
        z=1-x/a
        rows=witness(b,z,m)
        R=A(0)
        for j in range(p):
            r=R
            R=A((j+1)*(p+j+1))/(2*p*p)
            s=1+x*r/(1-a)
            S=1+X*R/(1-a)
            avg=average(a,x,X,r,R)
            if avg is None or not avg[0]>0: skip+=1; continue
            parts=coefficients(a,s,S,b,z,rows,avg)
            F=integral(parts,avg[0],K)
            total+=(X-x)*(R-r)*F
    return 3/PI*total,skip

if __name__=="__main__":
    spec=tuple(map(int,sys.argv[1:])) or (85,50,180,144,108,6)
    result,skip=compute(*spec)
    print(spec,result,"skipped",skip)
    print("lower",low(result),"/",U)
