"""Standalone directed reimplementation of the LONG_EDGE integral.

python3 -B gain_arb.py [n m j]
Needs python-flint. Does not read the target implementation or any results.
"""
from flint import arb as A,ctx,__version__
import sys
import json

def joint(d,s,t,u):
    # Three unit vectors with pairwise dot products bounded by s,t,u.
    # No sorting. Average over the directions of the two ends of s.
    if min(s.lower(),t.lower(),u.lower())<=-1:return A(0)
    if d==2:
        def angle(x):return A.atan2((1-x*x).max(0).sqrt(),x)/A.pi()
        theta=angle(s.min(1))
        a,b=angle((-t).max(-1)),angle((-u).max(-1))
        return ((a+b-theta).max(0)**2-(abs(a-b)-theta).max(0)**2-
                (a+b-2+theta).max(0)**2).max(0)/4
    if s>=1:return (1+t.min(1))*(1+u.min(1))/4
    if t>=1:return (1+s.min(1))*(1+u.min(1))/4
    if u>=1:return (1+s.min(1))*(1+t.min(1))/4
    if not (s<1 and t<1 and u<1):return A(0)
    C,D=-t,-u
    base=(s-D).max(0)*(1-C)
    q=s*D
    r2=(1-s*s)*(1-D*D)
    v=C-q
    delta=r2-v*v
    if delta>0:
        g=delta.sqrt()
        T=A.atan2(g,v)
        left=abs(s-D)
        right=abs(s+D)
        # Angles by the half-angle form of the primitive, avoiding
        # cancellation close to a tangency or a vanishing coefficient.
        y=(T/2).tan()
        phi=2*(y*(1-q+r2.sqrt())/left).atan() if left>0 else A.pi()
        psi=2*(y*right/(1+q+r2.sqrt())).atan()
        corr=(2*g-2*(C+q)*T-(1-C)*left*phi+(1+C)*right*psi)/(2*A.pi())
    elif delta<=0 and v<0:
        # Integrate over the full partial-overlap interval, T=pi.
        corr=-(C+q)-(1-C)*abs(s-D)/2+(1+C)*abs(s+D)/2
    else:corr=A(0)
    return (base+corr.max(0))/4

def cap(d,c):
    c=c.max(-1).min(1)
    if d==3:return (1-c)**2*(2+c)/4
    p=(1-c*c).max(0).sqrt()
    return (A.atan2(p,c)-p*c)/A.pi()

def lens(d,X,Z,L):
    h=(X*X-Z*Z+L*L)/(2*L)
    return X**d*cap(d,h/X)+Z**d*cap(d,(L-h)/Z)

class Radius:
    def __init__(self,a,c,r,t,third):
        self.a,self.c=a,c
        Y=c.min((1+a*(1-r))/2)
        self.m=Y+t if third else (r/2).max(r+Y+t-1)
        self.b=2*self.m-a*(1 if third else r)
        self.C=(2*self.m).max(1)
        self.B=(self.m/(1-c)).min(self.b/(1-a)).max(self.C)

    def __call__(self,k):
        return (self.m+self.c*k).min(self.b+self.a*k).min(self.B).max(self.C)

    def inverse(self,D):
        return ((D-self.m)/self.c).max((D-self.b)/self.a).max(0).min(D)

def rates(d,m,X,Z,x,z,R):
    h0=(1/X.c)/2
    radii=[h0+(Z.B-h0)*(i*i+2*i*m)/(3*m*m) for i in range(m+1)]
    H=[]
    growth=[]
    for k in radii:
        P,Q=X(k),Z(k)
        H.append(2*P**d+Q**d-lens(d,P,P,R)-lens(d,P,Q,1))
        rot=(R/x(k)+1/(x(k)*z(k)).sqrt())/6
        lin=k/Q*(1/(3*A.pi()) if d==2 else A(3)/16)
        growth.append(k**d*(A(1)/2+lin-rot))
    for i in range(m-1,-1,-1):
        H[i]=H[i].min(H[i+1])
    out=[]
    for j in (9,13,19,28):
        h=H[0]*j/10
        weights=[A(1)]+[(h/(h+w))**4 for w in growth[:-1]]+[A(0)]
        for i in range(m,0,-1):
            weights[i]=weights[i].max(weights[i+1])
        F=sum((p-q)*v for p,q,v in zip(weights,weights[1:],H))
        # Gamma of shape three. Keep the q-dependent exponential separate.
        out.append((2*(A(922784)/(10**6*d)+3*(1-F/h)).exp()/h**3/h.root(d),3/h))
    return out

def compute(d,n,m,j):
    if min(n,m,j)<2:raise ValueError('grid')
    a,c=(A(17)/20,A(3)/4) if d==2 else (A(3)/4,A(33)/50)
    ref=A.pi() if d==2 else 4*A.pi()/3
    kappa=A(61)/100 if d==2 else A(11)/16
    totals=[A(0),A(0)]
    for i in range(1,n):
        r=A(i)/n
        R=A(i+1)/n
        for k in range(n):
            t=A(2*k*k)/(n*n)
            T=A(2*(k+1)**2)/(n*n)
            x=Radius(a,c,r,t,False)
            if not x.B>1:continue
            X=Radius(a,c,R,T,False)
            Z=Radius(a,c,r,T,True)
            z=Radius(a,c,R,t,True)
            tab=rates(d,m,X,Z,x,z,R)
            mass=(R**d-r**d)*(T-t)
            for shell,(start,end,steps) in enumerate(((A(1),x.C,max(1,j//4)),(x.C,x.B,j))):
                if not end>start:continue
                for l in range(steps):
                    bottom=start+(end-start)*l/steps
                    top=start+(end-start)*(l+1)/steps
                    allowance=((1-c)*bottom).max((bottom+a*(r-bottom))/2)
                    required=1+(X.m-allowance).max(0)
                    A0=(1+r*r-required*required)/(2*r)
                    def cosine(L,P):
                        D=P(bottom).max(bottom)
                        return L/(2*top)-(D**2-bottom**2)/(2*L*bottom)
                    w=joint(d,A0,cosine(r,X),cosine(A(1),Z))
                    if not w.is_finite():raise ArithmeticError('angle')
                    if not w>0:continue
                    penalty=kappa*x.inverse(top)**d if shell else 0
                    score=A(0)
                    for pref,tau in tab:score=score.max(pref*(-tau*penalty).exp())
                    totals[shell]+=mass*(top**d-bottom**d)*score*w
    return [v/ref.root(d) for v in totals]

if __name__=='__main__':
    ctx.prec=128
    grid=list(map(int,sys.argv[1:])) or [24,18,12]
    for d in (2,3):
        q=compute(d,*grid)
        if not all(v>0 and v.is_finite() for v in q):raise ArithmeticError('score')
        print(json.dumps(dict(d=d,grid=grid,flint=__version__,core=str(q[0]),shell=str(q[1]),
                              increment_floor=int((sum(q)*10**17).lower().floor().fmpz()),denominator=10**17)),flush=True)
