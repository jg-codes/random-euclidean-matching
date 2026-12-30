"""Non-rigorous independent azimuthal integral of the averaged lens area."""
from math import pi, acos, cos, sin
from random import Random
import numpy as np
from angular import polar, A

def check(n=96):
    x,w=np.polynomial.legendre.leggauss(n)
    v=(1+x)*pi/2
    q=(1-np.cos(v))/2
    dq=w*np.sin(v)*pi/4
    rng=Random(11316692026)
    peak=0
    count=0
    for _ in range(500):
        alpha=rng.uniform(.30,1.56)
        beta=rng.uniform(.06,alpha)
        delta=rng.uniform(.03,min(alpha,pi/3))
        ca,cb,cc=cos(alpha),cos(beta),cos(delta)
        calc=float(polar(A(ca),A(cb),A(cc)))
        if delta<=alpha-beta: val=0.
        else:
            count+=1
            right=cos(alpha-beta)
            c=cc+(right-cc)*q[:,None]
            left=np.cos(beta+np.arccos(c))
            h=left+(ca-left)*q
            thr=(cb-h*c)/np.sqrt((1-c*c)*(1-h*h))
            inside=(ca-left)*np.arccos(np.clip(thr,-1,1))/(2*pi)
            val=(right-cc)*np.sum(dq[:,None]*dq*inside)
        peak=max(peak,abs(calc-val))
    print('500 trials,',count,'nonzero, maximum absolute difference',peak)
    if peak>1e-10: raise ArithmeticError('lune quadrature')
if __name__=='__main__': check()
