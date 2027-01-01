"""Numerical cross-check of the vertex terms. Requires NumPy. Uses independent
lens formulas and Gauss quadrature. This diagnostic is not interval arithmetic."""
import numpy as np
from math import pi

def lens_out(s,h,d):
    if d==2:
        t=np.sqrt((1+s+h)*(s+h-1)*(1+h-s)*(1+s-h))
        area=np.arctan2(t,s*s+1-h*h)+h*h*np.arctan2(t,s*s+h*h-1)-t/2
        return h*h-area/pi
    intersection=(1+h-s)**2*(s*s+2*s*(1+h)-3*(1-h)**2)/(16*s)
    return h**3-intersection

def main_and_base(d,n):
    a,B={2:(.85,.5),3:(.70,.26)}[d]
    p,w=np.polynomial.legendre.leggauss(n)
    x=B*(1+p[:,None])/2
    b=1-x/a
    s=1+x*(1+p[None,:])/(2*(1-a))
    h=(s-1)/a+b
    W=lens_out(1,b,d)
    V=lens_out(s,h,d)
    cos=(1+s*s-h*h)/(2*s)
    F=1-np.arccos(cos)/pi if d==2 else (1+cos)*.5
    main=B/2*np.sum(w[:,None]*(1-(1+W)**(-1-1/d)))
    kernel=s**(d-1)*F*((1+V)**(-2-1/d)-(1+V+W)**(-2-1/d))
    base=B*(d+1)/(4*(1-a))*np.sum(x*kernel*w[:,None]*w[None,:])
    return float(main),float(base)

def pair(n):
    x=np.arange(n+1)*.26/n
    b=1-x/.7
    r=1+x/.3
    shell=np.diff(r**3)/3
    witness=lens_out(1,b,3)
    result=[]
    for i in range(1,n):
        s=r[1:i+1]
        h=(s-1)/.7+b[i]
        cos=(s*s+1-h*h)/(2*s)
        alpha=np.arccos(cos)
        excluded=np.sin(alpha)*b[i]/9
        left=np.maximum(0,(1+cos)/2-excluded)*shell[:i]
        right=np.maximum(0,cos-excluded)*shell[:i]
        V=lens_out(s,h,3)
        E=(s**3-1)*(1-b[i+1]**2/4)
        Q=1+np.add.outer(V+E,V)
        kernel=Q**(-10/3)*(-np.expm1(-10/3*np.log1p(witness[i+1]/Q)))
        terms=np.outer(left,right)*kernel
        result.append(np.sum(np.triu(terms,1))+.5*np.trace(terms))
    return 28*.26/n*np.sum(result)

if __name__=='__main__':
    for d in (2,3):
        for n in (48,96):
            print(d,n,main_and_base(d,n))
    for n in (80,160,320):
        print('3D repeat',n,pair(n))
