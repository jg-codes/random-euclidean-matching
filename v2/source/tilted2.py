"""Directed planar repeat estimate via external companions.

See TILTED.md for argument. Requires Python and python-flint 0.9.0.
"""
import sys,time,flint
from flint import arb as A,ctx
from tilted3 import G,pers,ratiolow,logsec,ZERO,ONE
ctx.prec=96
PI=A.pi()
P=A(7)/2
def sq(x):return x*x
def pos2(x):return sq(x.max(0))
def turn(c):return c.acos()/(2*PI)
def outside(R,r,h):
    a=(R*R+r*r-h*h)/(2*R*r)
    b=(r*r+h*h-R*R)/(2*r*h)
    return h*h-(R*R*a.acos()+h*h*b.acos()-R*r*(1-a*a).sqrt())/PI
def amin(t,T,i,w):
    return turn(G(t,i,w).max(G(T,i,w)))
def amax(t,T,i,w):
    v=2*i*w-w*w
    if v<1:return turn(G(t,i,w))
    a=v.sqrt().max(t).min(T)
    return turn(G(a,i,w))
def maxcos(i,w):
    v=2*i*w-w*w
    return G(v.max(1).sqrt(),i,w)
def capmean(i,I,w,W,m,u):
    cm=u+(1/m-pers(w,u,W,i,m,I))/2
    delta=sq((2*I*W-W*W).max(1).sqrt()-1)/(2*i)
    return turn(cm-delta)
def qpart(r,R,rm,i,I,im,w,W,wm):
    # Mean outside area via gradient ranges
    h,H=i-W,I-w
    a0,a1=amin(r,R,i,W),amax(r,R,I,w)
    b0=turn(1-(r*r-W*W)/(2*I*H))
    b1=turn((1-(R*R-w*w)/(2*i*h)).max(0))
    dr=4*(R*a1-r*a0)
    di=2*(R*(2*PI*a1).sin()-r*(2*PI*a0).sin())/PI
    dh=2*(H*(1-2*b0)-h*(1-2*b1))
    return outside(rm,im,im-wm)+((R-r)*dr+(I-i)*di+(H-h)*dh)/4

def companion(a,b,c):
    # Given an angle uniform in [-c,c], add uniform noise on [-b,b].
    # Unnormalized mass of angles outside [-a,a].
    return pos2(c+b-a)-pos2(c-b-a)-pos2(b-c-a)
def H(t,u):
    y=t.max(0).min(u)
    return y*y/u*(1-y/(3*u))+(t-u).max(0)
def df(Q,W1):return Q**(-P-1)-(Q+W1)**(-P-1)

def pair2(n,m,k,g,h,sub=1,an=85,bn=50,steps=2,progress=False):
    a,B=A(an)/100,A(bn)/100
    if not(0<B<a<1 and min(n,m,k,g,h,sub,steps)>0):raise ArithmeticError("parameters")
    total=[ZERO]*steps
    knots=[A(i*(m+i))/(2*m*m) for i in range(m+1)]
    for ii in range(n):
        if progress and ii%10==0:print("x",ii,time.monotonic(),flush=True)
        x,z=B*ii/n,B*(ii+1)/n
        X=3*(z**4-x**4)/(4*(z**3-x**3))
        b,c=1-x/a,1-z/a
        W0,W1=outside(ONE,ONE,c),outside(ONE,ONE,b)
        Wm=outside(ONE,ONE,1-X/a)
        Wu=W1-(W1-W0)*(X-x)/(z-x)
        logW=logsec(W0,Wm,W1)
        alpha0=turn(1-b*b/2)
        shells=[]
        for j in range(k):
            t,T=1+b*j/k,1+b*(j+1)/k
            D=turn((1+t*t-b*b)/(2*t))
            shells.append((t,T,D,(T*T-t*t)/W0))
        low=[]
        for j in range(1,k):
            t,T=1+c*(j-1)/k,1+c*j/k
            D=turn((1+T*T-c*c)/(2*T))
            low.append((t,T,D,(T*T-t*t)/W1))
        data=[]
        for t,T in zip(knots,knots[1:]):
            r,R=1+x*t/(1-a),1+z*T/(1-a)
            u,U=x*(1-T)/a,z*(1-t)/a
            cr,Cr=turn(maxcos(R,u)),turn(maxcos(r,U))
            lr=sum((weight*pos2(D-(Cr-amax(tt,TT,R,u)).max(0)) for tt,TT,D,weight in shells),ZERO)
            lo=sum((weight*pos2(D-(cr-amin(tt,TT,r,U)).max(0)) for tt,TT,D,weight in low),ZERO)
            rmarks=[]
            for j in range(g):
                y=1+(r-1)*j/g
                y1=1+(r-1)*(j+1)/g
                w=y-(c+(y-1)/a)
                cy=turn(G(ONE,y,w))
                end=2*y-w
                vals=[]
                if end>y:
                    for ll in range(sub):
                        r0=y+(end-y)*ll/sub
                        r1=y+(end-y)*(ll+1)/sub
                        dvol=outside(r0,y,y-w)-(outside(r1,y,y-w) if ll+1<sub else ZERO)
                        D=turn(G(r0,y,w))
                        if not D>0:raise ArithmeticError("shell ratio")
                        vals.append((r0,r1*y1/y,D,dvol/(2*D),companion(cr,D,amax(r0,r1*y1/y,R,u))))
                V0=outside(y,y,y-w) if vals else ZERO
                if vals and not V0>0:raise ArithmeticError("nonpositive volume")
                rmarks.append((y1*y1-y*y,cy,V0,(y1/y)**2,vals))
            oshells=[]
            end=2*r-U
            if end>R:
                for j in range(h):
                    x0=R+(end-R)*j/h
                    x1=R+(end-R)*(j+1)/h
                    if j+1==h:continue
                    oshells.append((x0,x1,x1*x1-x0*x0,amin(x0,x1,r,U)))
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
                cmr=capmean(r,R,u,U,rm,um)
                cms=capmean(s,S,v,V,sm,vm)
                cg,Cg=amax(r,R,S,v),amin(r,R,s,V)
                if Cg>cs-Cr+alpha0:
                    rsm=rm*sm-(R-r)*(S-s)/4
                    cgm=turn(ratiolow(v,vm,V,r,rm,R)+(ratiolow(r,rm,R,s,sm,S)-pers(v,vm,V,r*s,rsm,R*S))/2)
                else:
                    cg,Cg,cgm=cs,Cs,cms
                l=1-cr-cs-cg
                L=1-Cr-Cs-Cg
                lower=l-(lr+ls)/2
                if not lower>0:raise ArithmeticError("angle guard")
                logA=2*logsec(lower,1-cmr-cms-cgm-(lr+ls)/2,L-(lr+ls)/2)
                loggeo=logW+logsec(r,rm,R)+logsec(s,sm,S)+logA
                Q=rm*(R+r)-R*r+qpart(r,R,rm,r,R,rm,u,U,um)+qpart(r,R,rm,s,S,sm,v,V,vm)
                Qu=R*R+outside(R,R,R-u)+outside(R,S,S-v)
                terms=[]
                base=ZERO
                # Earlier forbidden caps also overlap, conditional on angular success.
                common=(H(cr+cs-cg,L)-H(abs(cr-cs)-cg,L)).max(0)
                for dt,cy,V0,scale,vals in rmarks:
                    mass=2*cy*pos2(1-cy/(2*lower))
                    if vals:
                        loss=sum((vol*(red+companion(cs,D,amax(st,en,S,v))) for st,en,D,vol,red in vals),ZERO)/V0
                        gain=dt*(1-2*cr-2*cs+common-mass-loss).max(0)
                        terms.append((gain,V0,V0*scale))
                    base+=dt*mass
                for st,en,vol,a0 in oshells:
                    b0=amin(st,en,s,V)
                    base+=vol*(H(a0+b0-cg,L)-H(abs(a0-b0)-cg,L)).max(0)
                mass=(lo*(1-2*cs-2*cg).max(0)/2+lq*(1-2*cr-2*cg).max(0)/2-2*lr*ls).max(0)
                chord=r*s*mass*(Qu**(-P)-(Qu+W0)**(-P)-P*W0*(Qu+W0)**(-P-1))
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
        if not all(t.is_finite() for t in total):raise ArithmeticError(("non-finite sum",ii))
    return [t*15/(3*(1-a)**2) for t in total]

if __name__=="__main__":
    print(flint.__version__,flush=True)
    spec=tuple(map(int,sys.argv[1:])) or (104,96,96,10,16,2)
    start=time.monotonic()
    value=pair2(*spec)
    print("planar",spec,value,"time",time.monotonic()-start,flush=True)
