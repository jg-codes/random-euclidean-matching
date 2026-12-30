"""Directed lower sum for the spatial witness correction. Version using exact polar integration."""
from flint import arb as A,ctx
from cut3 import outside, half_nearest
import flint
import sys
ctx.prec=96
PI=A.pi()

def polar(a,b,c):
    """Integral in cos(delta) from c to one of the eligible spherical lune fraction.

    a=cos(alpha), b=cos(beta), c=cos(delta_max), 0<a<b<1. Ambiguous signs give zero.
    """
    r=((1-a*a)*(1-b*b)).sqrt()
    y=a*b
    if not (c>y-r and c<y+r):
        return A(0)
    u=(c-y)/r
    arc=u.acos()
    z=r*(1-u*u).sqrt()
    plus=(1+y)*arc-z-(a+b)*(((1+y)*u+r)/(1+c)).acos()
    minus=(1-y)*arc+z-(b-a)*(((1-y)*u-r)/(1-c)).acos()
    val=((1-c)*minus-(1+c)*plus)/(4*PI)
    return val if val.is_finite() and val>0 else A(0)

def bound(n,m,k):
    a,B=A(3)/4,A(8)/25
    dx=B/n
    p=A(7)/3
    total=total1=A(0)
    for i in range(1,n):
        x=i*dx
        b=1-x/a
        z=b-dx/a
        ds=x/((1-a)*m)
        dt=z/k
        W=outside(A(1),b)
        witness=[]
        for j in range(1,k):
            t=1+j*dt
            c=(1+t*t-z*z)/(2*t)
            if c<1:
                weight=(t**3-(t-dt)**3)/2
                witness.append((t,c,weight))
        for j in range(m):
            s=1+j*ds
            S=s+ds
            h=z+(s-1)/a
            H=b+(S-1)/a
            ca=(S*S+1-H*H)/(2*S)
            if not 0<ca<1:
                raise ArithmeticError('cap radius')
            J=A(0)
            for t,c,weight in witness:
                cb=(s*s+t*t-h*h)/(2*s*t)
                if not ca<cb<1:
                    continue
                J+=weight*polar(ca,cb,c)
            Q=1+outside(S,H)+W
            F=1-z*z/4
            if not (Q>J/F):
                raise ArithmeticError('Jensen guard')
            radial=(S**3-s**3)/3
            total+=radial*F*((Q-J/F)**(-p)-Q**(-p))
            total1+=radial*p*Q**(-p-1)*J
    return 4*dx*total,4*dx*total1

if __name__=='__main__':
    print('python-flint',flint.__version__,flush=True)
    spec=tuple(map(int,sys.argv[1:])) or (160,128,80)
    value,old=bound(*spec)
    print('3D cut',spec,value,'first order',old,flush=True)
