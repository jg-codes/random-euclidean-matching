"""Non-rigorous check of the continuum witness correction via direct quadrature.

Uses no code or tables from cut2.py. Integrates the full inverse-power
difference without a Taylor approximation. No clipping to alpha is used.
"""
import numpy as np
from numpy import pi

def cap_fraction(c):
    return (np.arccos(c)-c*np.sqrt(1-c*c))/pi

def outside(d,R):
    # Area of B((d,0),R) outside the unit disc, divided by pi.
    a=(1+d*d-R*R)/(2*d)
    b=(d*d+R*R-1)/(2*d*R)
    return R*R*(1-cap_fraction(b))-cap_fraction(a)

def integral(n):
    z,w=np.polynomial.legendre.leggauss(n)
    z,w=(z+1)/2,w/2
    total=0.
    for u,du in zip(z,w):
        x=u/2
        b=1-x/.85
        length=x/.15
        s=(1+length*z)[:,None,None]
        h=b+(s-1)/.85
        alpha=np.arccos((1+s*s-h*h)/(2*s))
        A=1+outside(1,b)+outside(s,h)
        angle=alpha+(pi-alpha)*z[None,:,None]
        t=(1+b*z)[None,None,:]
        D=np.arccos((1+t*t-b*b)/(2*t))
        gamma=np.arccos(np.clip((s*s+t*t-h*h)/(2*s*t),-1,1))
        # gamma <= pi/2 and D <= pi/3, so wrapped arcs cannot contribute.
        arc=np.maximum(0,np.minimum(D,angle+gamma)-np.maximum(-D,angle-gamma))
        V=np.sum(arc*t*w*b/pi,axis=2,keepdims=True)
        assert np.all(V>=0) and np.all(V<=outside(1,b)+.001)
        correction=(A-V)**(-2.5)-A**(-2.5)
        inner=np.sum(correction*w[None,:,None],axis=1,keepdims=True)*(pi-alpha)/pi
        total+=1.5*du*length*np.sum(w[:,None,None]*s*inner)
    return float(total)

if __name__=="__main__":
    for n in (16,32,64,96):
        print(n,integral(n),flush=True)
