"""Independent geometric diagnostics for gain.py.

Usage  python3 -B check_gain.py . [n m j | --records]
Needs NumPy. Does not certify lower bounds. Integrates a different angular
variable, including the case of two caps larger than hemispheres.
"""
from pathlib import Path
import sys
import hashlib
from math import pi, sqrt, atan2, fsum, exp
from importlib.util import spec_from_file_location,module_from_spec
import numpy as np
from check_loss import lens3
from strip_float import lens

def load(root):
    path=Path(root)/'gain.py'
    module=spec_from_file_location('comparison',path)
    g=module_from_spec(module)
    module.loader.exec_module(g)
    print('gain.py',hashlib.sha256(path.read_bytes()).hexdigest())
    return g


def arccos(x):
    return np.arccos(np.clip(x,-1,1))


def arc(alpha,beta,t):
    # Circular arcs of angular radii alpha,beta at angle t.
    union=np.minimum(np.minimum(2*pi,2*alpha+2*beta),alpha+beta+np.maximum(abs(alpha-beta),t))
    return (alpha+beta-union/2)/pi


nodes,weights=np.polynomial.legendre.leggauss(24)
def angular(d,spec):
    # Conditional on the separation t between y and z, the admissible
    # directions at p form the intersection of caps around -y and -z.
    A,u,v=np.clip(np.array(spec).T,-1.,1.)
    alpha,beta=arccos(-u),arccos(-v)
    lo=arccos(A)
    mid=np.maximum(lo,abs(alpha-beta))
    hi=np.maximum(mid,pi-abs(pi-alpha-beta))
    if d==2:
        return sum((b-a)*(arc(alpha,beta,a)+arc(alpha,beta,b))/(2*pi)
                   for a,b in [(lo,mid),(mid,hi),(hi,pi)])
    answer=(np.cos(lo)-np.cos(mid))*(1+np.minimum(u,v))/4
    answer+=(np.cos(hi)+1)*np.maximum(0,u+v)/4
    # Sine change of variables, with zero derivative at the two tangencies.
    # This smooths square-root terms at the endpoints.
    for x,w in zip(nodes,weights):
        t=mid+(hi-mid)*(1+np.sin(pi*x/2))/2
        jac=(hi-mid)*(pi/4)*np.cos(pi*x/2)
        with np.errstate(divide='ignore',invalid='ignore'):
            answer+=np.where(jac>1e-14,w*lens3(alpha,beta,t)*jac*np.sin(t)/2,0.)
    return answer

def calculate(d,n,m,j):
    a,c=(.85,.75) if d==2 else (.75,.66)
    pref=(pi if d==2 else 4*pi/3)**(-1/d)
    def radii(u,t,third):
        Y=min(c,(1+a*(1-u))/2)
        slack=1-u/2-Y
        if third:h=1.;price=Y+t
        else:h=u;price=u/2+max(0.,t-slack)
        b=2*price-a*h
        C=max(1.,2*price)
        B=max(C,min(price/(1-c),b/(1-a)))
        return price,b,C,B,lambda k:min(B,max(C,min(price+c*k,b+a*k)))
    def mass(X,Z,rho):
        return 2*X**d+Z**d-lens(d,X,X,rho)-lens(d,X,Z,1.)
    def coefficients(X,Z,x,z,rho):
        # x and z are lower envelopes, X and Z upper envelopes.
        levels=[(1+(2*y+y*y)*(2*c*Z[3]-1)/3)/(2*c) for y in np.linspace(0,1,m+1)]
        vols=[mass(X[4](k),Z[4](k),rho) for k in levels]
        lower=[]
        for k in levels[:-1]:
            angle=(rho/x[4](k)+1/sqrt(x[4](k)*z[4](k)))/6
            lin=(1/(3*pi) if d==2 else 3/16)*k/Z[4](k)
            lower.append((.5+lin-angle)*k**d)
        # Recombine the cumulative volumes by summation by parts.
        for i in reversed(range(m)):vols[i]=min(vols[i],vols[i+1])
        out=[]
        for h in (.9*vols[0],1.3*vols[0],1.9*vols[0],2.8*vols[0]):
            factors=[(1+w/h)**(-4) for w in lower]
            for i in reversed(range(m-1)):factors[i]=max(factors[i],factors[i+1])
            f=[1.]+factors+[0.]
            cost=fsum((f[i]-f[i+1])*vols[i] for i in range(m+1))
            pre=2*h**(-3-1/d)*exp(.922784/d+3*(1-cost/h))
            out.append((pre,3/h))
        return out
    totals=[]
    cuts=[(0.,0.,0.)]
    contributions=[(0.,0.)]
    for i in range(1,n):
        r=i/n
        R=(i+1)/n
        for p in range(n):
            t=2*(p/n)**2
            T=2*((p+1)/n)**2
            x,X=radii(r,t,False),radii(R,T,False)
            z,Z=radii(R,t,True),radii(r,T,True)
            if x[3]<=1.:continue
            coefs=coefficients(X,Z,x,z,R)
            for core,start,end,nums in ((True,1.,x[2],max(1,j//4)),(False,x[2],x[3],j)):
                if end<=start:continue
                for l in range(nums):
                    low=start+(end-start)*l/nums
                    high=start+(end-start)*(l+1)/nums
                    h=min(high,max(0.,(high-x[0])/c,(high-x[1])/a))
                    w=0. if core else (.61 if d==2 else 11/16)*h**d
                    q=max(u*exp(-v*w) for u,v in coefs)
                    def cosine(scale,other):
                        threshold=max(low,other[4](low))
                        return scale/(2*high)-(threshold**2-low**2)/(2*low*scale)
                    req=1.+max(0.,X[0]-max((1-c)*low,(a*r+(1-a)*low)/2))
                    cuts.append(((1+r*r-req*req)/(2*r),cosine(r,X),cosine(1.,Z)))
                    weight=pref*(R**d-r**d)*(T-t)*(high**d-low**d)*q
                    contributions.append((weight,0.) if core else (0.,weight))
        if len(cuts)>8000 or i+1==n:
            probs=angular(d,cuts)
            totals.append(probs@np.array(contributions))
            cuts=[(0.,0.,0.)]
            contributions=[(0.,0.)]
    return np.sum(totals,axis=0)

def stress(g,d):
    from itertools import product
    U=g.U
    rng=np.random.default_rng(126018)
    grid=sorted(set([0,1,-1,U//2,-U//2,U,-U,U-1,1-U]))
    cases=list(product(grid,repeat=3))+rng.integers(-U,U,size=(4096,3)).tolist()
    exact=angular(d,np.asarray(cases)/U)
    measured=np.asarray([g.angular(d,*xyz)/U for xyz in cases],dtype=float)
    if not np.all(np.isfinite(exact)):raise ArithmeticError('nonfinite')
    k=int(np.argmax(measured-exact))
    print(d,len(cases),'angular cases, max excess',float(measured[k]-exact[k]),cases[k])
    if measured[k]-exact[k]>1e-8:raise ArithmeticError((d,cases[k],exact[k],measured[k]))


if __name__=='__main__':
    g=load(Path(sys.argv[1]).resolve())
    records=sys.argv[2:]==['--records']
    if not records:grid=list(map(int,sys.argv[2:])) or [24,18,12]
    for d in (2,3):
        stress(g,d)
        if records:
            import json
            path=Path(sys.argv[1])/f'gain{d}.json'
            print(path.name,hashlib.sha256(path.read_bytes()).hexdigest())
            v=json.loads(path.read_text())
            if v['simple'] or v['d']!=d:raise ValueError('unsupported records')
            grid=[v[x] for x in ('n','m','j')]
        else:
            v=g.gain(d,*grid)
        if v['increment_floor']-v['core_floor']-v['shell_floor'] not in (0,1):
            raise ArithmeticError('sum of floors')
        raw=np.array([v['core_floor'],v['shell_floor']])/v['denominator']
        alt=calculate(d,*grid)
        print(d,grid,'core & shell floors',raw.tolist(),'float',alt.tolist(),'gain',v['increment_floor']/v['denominator'])
        print('relative differences',((alt-raw)/raw).tolist())
        if not np.all((alt>=raw-1e-10)&(alt<=raw*1.01+1e-10)):raise ArithmeticError('discrepancy')

