"""Directed gains from mutual nearest pairs not used by an active triple."""
from flint import arb as A,ctx
import sys
ctx.prec=96
PI=A.pi()
Z=A(0)
O=A(1)
def clamp(c):return c.min(1).max(-1)
def ac(c):
    if c.abs_upper()<1:return c.acos()
    lo=clamp(c.lower())
    hi=clamp(c.upper())
    return hi.acos().union(lo.acos())
def fp(d,x):return x/PI if d==2 else (1-x.cos())/2
def fs(d,c):return ac(c)/PI if d==2 else (1-clamp(c))/2
def av(d,x):return PI*x if d==2 else ac(1-2*x)
def curvature(d):return O/(3*PI) if d==2 else A(3)/16
def cap(c,d,up):
    t=clamp(c.lower() if up else c.upper())
    if t==1:return Z
    if t==-1:return O
    if d==2:return (t.acos()-t*(1-t*t).sqrt())/PI
    return (2-3*t+t*t*t)/4
def lens(d,r,s,z,up=True):
    # Directed enclosures of overlap at the specified radii and distance.
    if z>=r+s:return Z
    v=r*r-s*s
    w=z*z
    return r**d*cap((w+v)/(2*r*z),d,up)+s**d*cap((w-v)/(2*s*z),d,up)
def union(d,u,v,h):
    # angular cost of two caps with widths u,v and separation h
    return fp(d,u.max(v))+fp(d,u.min(v)).min((h-abs(u-v)).max(0)/(2*PI))
def both(d,b,g,t):
    # upper bound on fraction avoiding caps of widths b,g and separation t
    if d==2:
        u=b+g
        return 1-(u+u.min(t.max(abs(b-g))))/(2*PI)
    F,G=fp(d,b),fp(d,g)
    if not b+g>0:return O
    return 1-(F+G-((1-t/(b+g)).max(0)*(F+G)/2).min(F).min(G))
def width(s,t,h):
    return ac((s*s+t*t-h*h)/(2*s*t))
def angle(s,t,h):
    # upper angle opposite h with adjacent sides >=s and >=t
    p=s.max(t)
    q=s.min(t)
    return width(p,(q*q).max(p*p-h*h).sqrt(),h)
def rootlo(u):return u.lower().max(0).sqrt()

def volume_bound(d,k,M,u,L,delta,e0,j):
    # Radius k at the witness center. Origin ball radius M at distance >=u.
    # Other balls at distance >=L, radius <=L. Supplement via direct lens.
    cur=curvature(d)
    m=M.max(L)
    q=O/2-(e0+delta)/(2*PI)
    return k**d*(q+cur*k/m)

def exterior_witness(d,U,S,R,b,y,pair):
    # U upper radius of the void sphere at the origin.
    # Test radius b at its surface. Other two balls enlarged to radius pair.
    z=pair+y
    e0=angle(O,z,S)
    delta=width(z,z,R)
    base=volume_bound(d,b,U,U,pair,delta,e0,y)
    base+=(delta+e0)/(2*PI)*y**d
    base+=curvature(d)*y**(d+1)*(1/U-1/U.max(pair))
    J=lens(d,b,pair,z)
    added=J.min(delta/(2*PI)*(b**d-y**d))
    return base.max(b**d-lens(d,b,U,U)-J-added).max(0)

def closest_witness(d,a,l,L,R,b,y,H):
    # q is nearest outsider at distance >=1+y from the tag
    u=1+y
    k=b.max((a*b+y)/(1+a)).min(l)
    e0=angle(u,l,O)
    delta=width(l,l,R)
    c=curvature(d)
    j=y.min(k)
    def score(p,M):
        V=volume_bound(d,p,M,u,L,delta,e0,j)+e0/(2*PI)*j**d
        V+=c*j**(d+1)*(1/L-1/M)
        J=lens(d,p,L,L)
        cost=J.min(delta/(2*PI)*p**d)
        return V.max(p**d-J-cost-lens(d,p,M,u))
    big=(b+y/a).min(H)
    return score(k,O).max(score(big,1+a*(big-b))).max(0)

def exposure(d,kind,s,r,R,l,L,D,levels,n):
    # w on sphere r about v, e.g. v=e when kind=1 or 2.
    if kind==0:frac=1-fs(d,r/(2*L))
    else:frac=1-fs(d,(1+r*r-D*D)/(2*r))
    weights=[Z]*len(levels)
    f=ac(r/(2*L))
    for i in range(n):
        co=(PI*(1-frac*(n-i)/n)).cos() if d==2 else 2*frac*(n-i)/n-1
        M=s.max(rootlo((s-R).max(0)**2+2*s*r*(1-co)))
        delta=angle(s,M,R)
        if kind==1:
            delta0=av(d,1-frac*(n-i-1)/n)
            delta1=angle(M,r,O)
        for j,y in enumerate(levels):
            if kind==1:
                u=angle(O,l,1+y)
                v=angle(M,l,1+y)
                gain=(1-union(d,u,f,delta0)).max(0)+(1-union(d,v,f,delta1)).max(0)
            else:
                radius=R+y if kind==0 else 1+y
                tag=O if kind==0 else l
                gain=(1-union(d,angle(s,tag,radius),angle(M,tag,radius),delta)).max(0)
            weights[j]+=gain
    return [w*frac/n for w in weights]

def competitors(d,a,X,m):
    b=1-X/a
    t=O
    for i in range(1,m+1):
        T=1+X/(1-a)*A(i*(i+m))/(2*m*m)
        h=b+(t-1)/a
        beta=width(O,t,h)
        yield t,T,h,beta,T**d-t**d
        t=T

def severity(d,s,S,l,L,R,t,T,h,phi):
    # shell bound for a candidate whose polar angle from v is at least phi
    if phi is None:
        D=l.max(h)
        E=D
    else:
        D=l.max(h).max(rootlo((s-T).max(t-S).max(0)**2+2*s*t*(1-phi.cos())))
        phi2=(phi-width(s,s,R)).max(0)
        E=l.max(h).max(D-R).max(rootlo((s-T).max(0)**2+2*s*t*(1-phi2.cos())))
    alpha=angle(t,D,S)
    beta=angle(D,E,R)
    return h**d*(O/2-(alpha+beta)/(2*PI)+curvature(d)*h/T.max(L)).max(0)

def scores(d,kind,a,B,s,S,l,L,r,R,b,rows,levels,k):
    U=O
    P=A(3*d+1)/d
    begin=O
    if kind==1:
        H=l.max(((1+a)*l-a*R).min((1+B)*l).min(7*l/5))
        W=[closest_witness(d,a,l,L,R,b,y,H) for y in levels]
    elif kind==2:
        U=L
        begin=l
        b=b+(begin-1)/a
        l=L=O
        W=[exterior_witness(d,U,S,R,b,y,O) for y in levels]
    else:
        theta=[width(O,S,R+y) for y in levels]
        W=[exterior_witness(d,U,S,R,b,y,R) for y in levels]
    H=U**d+2*L**d-lens(d,U,L,S,False)-lens(d,L,L,R,False)
    main=[H**(-P)-(H+w)**(-P) for w in W]
    bad=[Z]*len(W)
    for t,T,h,beta,vol in rows:
        if T<=begin:continue
        if kind==2:vol=(T**d-t.max(begin)**d).max(0)
        if kind:
            psi=beta.max(width(O,T,l))
        else:
            c=((s*s+t*t-h*h)/(2*s*t)).max((S*S+t*t-h*h)/(2*S*t))
            psi=ac((T/(2*s)).min(c))
        start=fp(d,psi)
        gap=(1-start)/k
        Amax=[1-start]*len(W) if kind else [both(d,beta,psi,f) for f in theta]
        v=Z
        for j in range(k):
            if all(p<=j*gap for p in Amax):break
            phi=av(d,start+j*gap) if j else None
            v=v.max(severity(d,s,S,l,L,R,t,T,h,phi))
            Q=H+v
            first=Q**(-P-1)
            for i,(p,w) in enumerate(zip(Amax,W)):
                if p<=j*gap:continue
                mass=vol*(p-j*gap).min(gap).max(0)
                bad[i]+=mass*(first-(Q+w)**(-P-1))
    if kind==0 and s>R:
        gain=2*((s**d-R**d)*(1-fs(d,r/(2*s)))-lens(d,O,s,s)+lens(d,O,R,s,False)).max(0)
        alpha=O/3-angle(O,r,S)/(2*PI)
        F=b**d*(alpha+curvature(d)*b/R.max(1)).max(0)
        for i,w in enumerate(W):
            bad[i]-=gain*(H**(-P-1)-(H+w)**(-P-1)-(H+F)**(-P-1)+(H+F+w)**(-P-1))
    return [u*(-P*v/u).exp() if u>0 else Z for u,v in zip(main,bad)]

def grid(a,n,kind):
    z=Z
    for i in range(1,n+1):
        w=(1-a)*i/n
        if kind:weight=(w-z)*(z+w)/2
        else:weight=(w-z)*(1-a+(2*a-1)*(z+w)/(2*(1-a)))
        yield z,w,weight
        z=w
    for i in range(1,2*n+1):
        w=1-a+a*A(i*(i+2*n))/(8*n*n)
        if kind:weight=(w-z)*(1-a)
        else:weight=(w-z)*(2-z-w)/2
        yield z,w,weight
        z=w

def calc(d,an,bn,n,p,m,k,l,j,gsize,kind):
    a,B=A(an)/100,A(bn)/100
    if not(d in (2,3) and O/2<a<1 and 0<B<a and min(n,p,m,k,l,j,gsize)>0):
        raise ArithmeticError("invalid input")
    total=Z
    cells=list(grid(a,p,kind))
    for i in range(n):
        x=B*i/n
        X=B*(i+1)/n
        xweight=(X**3-x**3)/(3*a*([1-a,a,O][kind]))
        b=1-X/a
        rows=list(competitors(d,a,X,m))
        for t,T,weight in cells:
            levels=[b*i/l for i in range(l+1)]
            if kind:
                s=S=O
                v=1-X*(1-t)/a
                V=1-x*(1-T)/a
                r=b
                top=v.min(1-X)
                R=V.min(1-x)
                D=1+X*T.min(1-a)
                if kind==1:
                    levels.extend([b+(1+a)*(v-b)*idx/2 for idx in (1,2)])
                else:
                    v,V=1+x*(1-T),1+X*(1-t)
                    c=b+(v-1)/a
                    levels=[c*i/l for i in range(l+1)]
                bins=1
            else:
                s=v=1+x*t/(1-a)
                S=V=1+X*T/(1-a)
                def ends(z):
                    y=z/(1-a)
                    return (y-1)/a, y.min(2*y-1)
                u,h=ends(t)
                r=1+(x*u).min(X*u)
                top=1+(x*h).min(X*h)
                u,h=ends(T)
                upper=1+(x*u).max(X*u)
                R=1+(x*h).max(X*h)
                D=O
                bins=gsize
            for b0 in range(bins):
                lo=r+(top-r)*b0/bins
                hi=r+(top-r)*(b0+1)/bins
                rr=R if kind else upper+(R-upper)*(b0+1)/bins
                E=exposure(d,kind,s,lo,rr,v,V,D,levels,j)
                g=scores(d,kind,a,B,s,S,v,V,lo,rr,b,rows,levels,k)
                if not all(q.is_finite() for q in g+E):
                    raise ArithmeticError((x,t,g,E))
                best=area=Z
                for q,u in zip(g,E):
                    area+=(q-best).max(0)*u
                    best=best.max(q)
                mean=(lo+hi)/2 if d==2 else (lo*lo+lo*hi+hi*hi)/3
                total+=xweight*weight*v**(d-1)*mean*area/bins
    return (d+1)*(2*d+1)*total

if __name__=="__main__":
    spec=tuple(map(int,sys.argv[1:]))
    for kind in (0,1,2):
        u=calc(*spec,kind)
        print(spec,"kind",kind,u,"lower",(u*10**17).lower().floor().fmpz(),"/",10**17,flush=True)
