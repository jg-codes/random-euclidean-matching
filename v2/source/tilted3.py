"""Directed 3D repeat estimate via external companions and angular convolution.

See TILTED.md for the argument. Requires Python and python-flint 0.9.0.
"""
import sys,time
import flint
from flint import arb as A,ctx

ctx.prec=96
PI8=8*A.pi()
ONE=A(1)
ZERO=A(0)
P=A(10)/3

def conv(a,b,c,upper):
    """Probability of q in cap c, p in cap b and outside cap a about q."""
    fallback=(1-b)*(1-c)/4 if upper else ZERO
    if not b<1 or not c<1:return fallback
    extra=(a-b).max(0)*(1-c)/4
    a,b=a.min(b),a.max(b)
    if not b<1:return fallback
    q=a*b
    r=((1-a*a)*(1-b*b)).sqrt()
    if c>=q+r:return extra
    if c<=q-r:return extra+(a-c)*(1-b)/4
    if not(q-r<c and c<q+r):return fallback
    u=(c-q)/r
    arc=u.acos()
    z=r*(1-u*u).sqrt()
    X=(((1-q)*u-r)/(1-c)).acos()
    Y=(((1+q)*u+r)/(1+c)).acos()
    val=extra+((1+c)*(a+b)*Y-(1-c)*(b-a)*X+2*(z-(c+q)*arc))/PI8
    return val.max(0) if val.is_finite() else fallback

def overlap(c,g,mu,upper):
    return ((1-c-2*mu)*(1-g)/4+conv(c,g,1-2*mu,upper)).max(0)

def outside(R,r,h):
    return h**3-(R+h-r)**2*(r*r+2*r*(R+h)-3*(R-h)*(R-h))/(16*r)

def G(t,r,w):
    return (w/t+(t*t-w*w)/(2*r*t)).min(1)

def W(b):
    return b**3*(8+3*b)/16

def logsec(lo,mu,hi):
    if not lo>0:raise ArithmeticError("nonpositive log")
    if not hi>lo:return lo.log()
    return lo.log()+(mu-lo)*(hi/lo).log()/(hi-lo)

def pers(lo,mu,hi,a,m,z):
    x=lo/z
    y=hi/a
    return mu*(x+y)-x*y*m

def ratiolow(lo,mu,hi,a,m,z):
    return (mu-(hi-lo)*(z-a)/(4*m))/m

def h3(t,T,mu,a,x,z):
    v=(t/(1-a)-1)/a
    w=(T/(1-a)-1)/a
    lo=1+(x*v).min(z*v)
    hi=1+(x*w).max(z*w)
    return (mu-lo)*(hi*hi+hi*lo+lo*lo)+lo**3

def df(Q,W1):
    return Q**(-P-1)-(Q+W1)**(-P-1)

def pair3(n,m,k,g,h,sub=1,an=75,bn=32,steps=2,progress=False):
    a,B=A(an)/100,A(bn)/100
    if not (0<B<a<1 and (1-a+B)**2<1-a*a and min(m,n,k,g,h,sub,steps)>0):
        raise ArithmeticError("parameters")
    total=[ZERO]*steps
    # convex radial knots
    knots=[A(i*(m+i))/(2*m*m) for i in range(m+1)]
    for ii in range(n):
        if progress and ii%10==0:print("x",ii,time.monotonic(),flush=True)
        x,z=B*ii/n,B*(ii+1)/n
        X=3*(z**4-x**4)/(4*(z**3-x**3))
        b,c=1-x/a,1-z/a
        W0,W1=W(c),W(b)
        Wm=W(1-X/a)
        Wu=W1-(W1-W0)*(X-x)/(z-x)
        logW=logsec(W0,Wm,W1)
        shells=[]
        for j in range(k):
            t,T=1+b*j/k,1+b*(j+1)/k
            D=(1+t*t-b*b)/(2*t)
            shells.append((t,D,(T**3-t**3)/W0))
        low=[]
        for j in range(1,k):
            t,T=1+c*(j-1)/k,1+c*j/k
            D=(1+T*T-c*c)/(2*T)
            low.append((t,T,D,(T**3-t**3)/W1))
        data=[]
        for t,T in zip(knots,knots[1:]):
            r,R=1+x*t/(1-a),1+z*T/(1-a)
            u,U=x*(1-T)/a,z*(1-t)/a
            cr,Cr=G(ONE,R,u),G(ONE,r,U)
            if not (2*r*U-U*U<1 and 2*R*u-u*u<1):
                raise ArithmeticError("angular monotonicity")
            lr=sum((weight*conv(Cr,G(tt,R,u),D,True) for tt,D,weight in shells),ZERO)
            lo=sum((weight*conv(cr,G(TT,r,U),D,False) for tt,TT,D,weight in low),ZERO)
            rmarks=[]
            for j in range(g):
                y=1+(r-1)*j/g
                y1=1+(r-1)*(j+1)/g
                w=y-(c+(y-1)/a)
                cy=G(ONE,y,w)
                fr=(1-cy)/2
                ct1=G(y,R,u)
                er=conv(Cr,ct1,cy,True)/fr
                end=2*y-w
                vals=[]
                if end>y:
                    for ll in range(sub):
                        r0=y+(end-y)*ll/sub
                        r1=y+(end-y)*(ll+1)/sub
                        dvol=outside(r0,y,y-w)-(outside(r1,y,y-w) if ll+1<sub else ZERO)
                        D=G(r0,y,w)
                        if not D<1:raise ArithmeticError("shell ratio")
                        vals.append((r0,D,2*dvol/(1-D),conv(ct1,D,G(r0,R,u),True)))
                V=outside(y,y,y-w) if vals else ZERO
                if vals and not V>0: raise ArithmeticError("nonpositive volume")
                rmarks.append((y,y1**3-y**3,cy,fr,ct1,er,V,(y1/y)**3,vals))
            oshells=[]
            end=2*r-U
            if end>R:
                for j in range(h):
                    x0=R+(end-R)*j/h
                    x1=R+(end-R)*(j+1)/h
                    oshells.append((x1,x1**3-x0**3,G(x1,r,U)))
            data.append((t,T,r,R,u,U,cr,Cr,lr,lo,rmarks,oshells))
        for i,(t,T,r,R,u,U,cr,Cr,lr,lo,rmarks,oshells) in enumerate(data):
            for j in range(i,m):
                y,Y,s,S,v,V,cs,Cs,ls,lq,_,_=data[j]
                wt=(T-t)*(Y-y)
                if i==j:
                    wt=wt/2
                    tr,ts=(2*t+T)/3,(t+2*T)/3
                else:
                    tr,ts=(t+T)/2,(y+Y)/2
                rm,sm=1+X*tr/(1-a),1+X*ts/(1-a)
                um,vm=X*(1-tr)/a,X*(1-ts)/a
                cg,Cg=G(r,S,v),G(R,s,V)
                cmr=um+(1/rm-pers(u,um,U,r,rm,R))/2
                cms=vm+(1/sm-pers(v,vm,V,s,sm,S))/2
                rsm=rm*sm-(R-r)*(S-s)/4
                cgm=ratiolow(v,vm,V,r,rm,R)+(ratiolow(r,rm,R,s,sm,S)-pers(v,vm,V,r*s,rsm,R*S))/2
                L1,L2=(1+cs)/2-ls,(cr+cg)/2-lr
                R1,R2=(1+Cs)/2-ls,(Cr+Cg)/2-lr
                tang=overlap(Cr,Cg,(1-cs)/2+ls,False)
                A0=L1*L2+tang
                Aup=(1+Cs)*(Cr+Cg)/4+overlap(Cr,Cg,(1-Cs)/2,True)
                if not (Aup>0 and A0>0 and L1>0 and L2>0):
                    raise ArithmeticError("angle guard")
                logA=logsec(L1,(1+cms)/2-ls,R1)+logsec(L2,(cmr+cgm)/2-lr,R2)+(1+tang/(R1*R2)).log()
                loggeo=logW+2*(logsec(r,rm,R)+logsec(s,sm,S))+logA
                r2=rm*(R+r)-R*r
                Q=h3(t,T,rm-um,a,x,z)+h3(y,Y,sm-vm,a,x,z)
                Q+=3*(r2*(um+vm)+(R*R-r*r)*(U+V-u-v)/4)/4-(um**3+vm**3)/4
                Q+=3*(pers(r*r-U*U,r2-um*um,R*R-u*u,r,rm,R)+pers(r*r-V*V,r2-vm*vm,R*R-v*v,s,sm,S))/16
                Qu=R**3+outside(R,R,R-u)+outside(R,S,S-v)
                terms=[]
                base=ZERO
                Aup-=((cs+cg)*lo).max((cr+cg)*lq)/2
                if not Aup>0:raise ArithmeticError("upper angle guard")
                angle_ratio=((cr+cs)/2-lr-ls).max(0)/Aup
                for l,dt,cy,fr,ct1,er,V0,scale,vals in rmarks:
                    ct2=G(l,S,v)
                    eq=conv(Cs,ct2,cy,True)/fr
                    mass=fr*(1-(er*(1+Cs)+eq*(1+Cr))/(2*A0)).max(0)
                    if vals:
                        loss=sum((vol*(red+conv(ct2,D,G(st,S,v),True)) for st,D,vol,red in vals),ZERO)/V0
                        common=angle_ratio*conv(cg,ct1,ct2,False)
                        gain=dt*((ct1+ct2)/2+common-mass-loss).max(0)
                        terms.append((gain,V0,V0*scale))
                    base+=dt*mass
                O=sum((dv*conv(cg,G(x1,s,V),d,False) for x1,dv,d in oshells),ZERO)
                base+=O*angle_ratio
                mass=(lo*(cs+cg)/4+lq*(cr+cg)/4-2*lr*ls).max(0)
                chord=(r*s)**2*mass*(Qu**(-P)-(Qu+W0)**(-P)-P*W0*(Qu+W0)**(-P-1))
                reduction=ZERO
                area=wt*(z**3-x**3)
                geo=loggeo.exp()/Wu
                for stage in range(steps):
                    # Improve the gamma reference rate using the previous valid reduction.
                    hold=Qu-reduction
                    if not hold>0:raise ArithmeticError("tilt guard")
                    norm=2*df(hold,W1)
                    reduction=base+sum((gain*(1-(df(hold+lowv,W1)+df(hold+highv,W1))/norm)
                                        for gain,lowv,highv in terms),ZERO)
                    q=Q-reduction
                    if not q>0:raise ArithmeticError("void guard")
                    total[stage]+=area*(geo*(q**(-P)-(q+Wu)**(-P))+chord)
        if not all(t.is_finite() for t in total):raise ArithmeticError("non-finite sum")
    return [t*28/(3*(1-a)**2) for t in total]

if __name__=="__main__":
    print(flint.__version__,flush=True)
    spec=tuple(map(int,sys.argv[1:])) or (100,88,96,10,16,2)
    start=time.monotonic()
    value=pair3(*spec)
    print("spatial",spec,value,"time",time.monotonic()-start,flush=True)
