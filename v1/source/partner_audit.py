"""Independent, floating diagnostic of the partner-event sums. Requires NumPy.

Computes the same right-endpoint lower approximations with real constants
and unrounded intermediate quantities. Uses surface measures directly.
This is a numerical cross-check, not an interval certificate.
"""
from pathlib import Path
import json
from math import gamma, pi
import sys
import numpy as np

def estimate(d,n,m):
    a,c = (.85,.75) if d==2 else (.7,.63)
    v=pi if d==2 else 4*pi/3
    x=np.arange(n+1,dtype=np.int64)*100000000//n
    z=x/1e8
    low,high=z[:-1,None],z[1:,None]
    left,right=[np.concatenate([(1+u)*2**j for j in range(4)]) for u in (z[:-1],z[1:])]
    top=(left*50000000+1e-6).astype(int)/1e8
    peak=np.minimum(c,(1+a*(1-low))/2)
    def bound_z(w):
        return np.maximum(peak,np.maximum((1-c)*w, ((1-a)*w+a)/2))
    def bound_pair(w):
        return peak+np.maximum((1-c)*w-low/2,(1-a)*(w-low)/2)
    bs=[bound_z(right),np.minimum(bound_z(right+1+high),bound_pair(right)),
        bound_z(np.hypot(right,.5)),bound_z(np.hypot(right,1)),
        bound_pair(np.hypot(right,high/2))]
    # A vertex cap, two combined half-segments, and the short edge.
    fan=d*v*left**(d-1)
    sector=.5-high/6
    edge=1 if d==2 else pi*left
    weights=[fan*sector,fan*(1-sector),edge,edge,low*edge]
    angle=(pi+low if d==2 else 2*pi*(1+low/2))
    if d==2:
        angle+=low**3/24
    perimeter=1+high+np.sqrt(1+high**2+(4/pi if d==2 else 1)*high)
    shell=d*v*angle*low**(d-1)*(high-low)*(right-left)
    out={}
    count=0.0
    for b,factor,key in zip(bs,weights,['third','other','edge-near','edge-far','short-edge']):
        h=np.maximum(0,(top-b)/m)
        kernel=np.zeros_like(h)
        for j in range(1,m+1):
            g=np.minimum(top,b+j*h)
            L=np.maximum(right,g/(1-c))
            k=(left-g)/c
            w=v*k**d/2
            void=(high/2+perimeter*L if d==2 else high*L+pi/2*perimeter*L**2)+v*L**d
            void-=v*np.minimum(k,L-right)**d/2
            p=3+1/d
            kernel+=void**(-p)*(-np.expm1(-p*np.log1p(w/void)))
        out[key]=float(np.sum(kernel*h*factor*shell))*gamma(p)/d
        event=void**(-3)*(-np.expm1(-3*np.log1p(w/void)))
        count+=float(np.sum(event*(h>0)*factor*shell))*2/d
    return out,3*count

if __name__=='__main__':
    for line in Path(sys.argv[1]).read_text().splitlines():
        spec=json.loads(line)
        d,n,m=[spec[k] for k in ('d','N','M')]
        out,participation=estimate(d,n,m)
        print(d,n,m,out,sum(out.values()),'vs',spec['gain'])
        for key in out:
            ratio=float(spec['by_sector'][key])/out[key]
            if not .999<ratio<=1:
                raise ArithmeticError((d,key,ratio))
        print('Participation',participation,'vs',spec['participation'])
        if abs(participation-float(spec['participation']))>0.000005:
            raise ArithmeticError('Participation mismatch')
