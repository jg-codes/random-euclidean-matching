"""Numerical cross-check of the mean-shell cap formula, not a proof."""
from math import sqrt,pi,acos
from random import Random
from scipy.integrate import quad
from triple import U,angular3,lens

def check(ok):
    if not ok: raise ArithmeticError('cap or volume discrepancy')

def direct(a,c,d):
    # Integrate the nonnegative overlap derivative instead of the primitive.
    q=a*d
    r=sqrt((1-a*a)*(1-d*d))
    hi=q+r
    low=max(c,q-r)
    base=max(0,a-d)*(1-c)
    if low>=hi:return base
    delta=hi-low
    def integrand(t):
        v=delta*t*t
        x=hi-v
        return 2*delta*t*(x-c)*sqrt(max(0,v*(2*r-v)))/((1+x)*((1-hi)+v))
    return base+quad(integrand,0,1,epsabs=1e-11,limit=200)[0]/pi

def diagnostic():
    gen=Random(8361)
    err=loss=0
    worst=0
    for i in range(6000):
        A=gen.randrange(U//2+1)
        C=gen.randrange(U+1)
        D=gen.randrange(-U,U+1) if i%5 else A
        exact=direct(A/U,C/U,D/U)
        approx=angular3(A,C,D)/U**2
        check(approx<=exact+1e-10)
        if (C*U-A*D)**2<(U*U-A*A)*(U*U-D*D):
            err=max(err,exact-approx)
        else:
            loss=max(loss,exact-approx)
        if i%10==0:
            # Independent integration of the admitted azimuth over two polar cosines.
            import numpy as np
            if i==0:
                x,w=np.polynomial.legendre.leggauss(144)
                x,w=(x+1)/2,w/2
                weights=w[:,None]*w[None,:]
            p=C/U+(1-C/U)*x[:,None]
            q=D/U+(1-D/U)*x[None,:]
            threshold=(A/U-p*q)/np.sqrt((1-p*p)*(1-q*q))
            result=(1-C/U)*(1-D/U)*np.sum((1-np.arccos(np.clip(threshold,-1,1))/pi)*weights)
            worst=max(worst,abs(result-exact))
    print("Maximum primitive loss",err,"outside partial branch",loss)
    print("Maximum azimuth discrepancy",worst)
    check(err<.0005 and worst<.0004)
    for d in (2,3):
        spread=0
        for i in range(5000):
            a,b,c=[gen.randrange(U//4,8*U) for j in range(3)]
            def seg(a,b):
                u=max(-1,min(1,(a*a+c*c-b*b)/(2*a*c)))
                return ((acos(u)-u*sqrt(1-u*u))/pi if d==2 else (1-u)**2*(2+u)/4)*(a/U)**d
            true=seg(a,b)+seg(b,a)
            low,high=lens(a,b,c,d)
            check(low/U**d<=true+1e-10 and true<=high/U**d+1e-10)
            spread=max(spread,(high-low)/max(1,low))
        print(d,"D lens tests passed")

if __name__=='__main__':diagnostic()
