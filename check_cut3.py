"""Numerical stress test for the spherical formula, not a proof of the bound.
Use NumPy and python-flint. Run in the directory containing cut3.py.
"""
from math import cos, sin, pi
from random import Random
import numpy as np
from cut3 import A,lune

nodes,weights=np.polynomial.legendre.leggauss(160)

def polar(alpha,beta,delta):
    # Condition on h, the dot product with e. h is uniform on [-1,1].
    # Smooth the square-root endpoints of the azimuthal integral.
    lo=cos(beta+delta)
    hi=min(cos(alpha),cos(beta-delta))
    if hi<=lo:
        return 0.
    s=(nodes+1)*pi/2
    h=(hi+lo)/2-(hi-lo)/2*np.cos(s)
    density=weights*(hi-lo)*pi/8*np.sin(s)
    threshold=(cos(beta)-h*cos(delta))/(sin(delta)*np.sqrt(1-h*h))
    return float(np.sum(density*np.arccos(np.clip(threshold,-1,1)))/pi)

def check():
    rng=Random(1131669)
    cases=[(.9,.6,.1),(.7,.4,.7),(.4,.25,.85),(.3,.15,.1500001),(.5,.4,.899999)]
    for _ in range(500):
        alpha=rng.uniform(.25,1.4)
        beta=rng.uniform(.02,alpha)
        delta=rng.uniform(.01,pi/3)
        cases.append((alpha,beta,delta))
    errors=[]
    for angles in cases:
        args=[A(x) for x in angles]
        ref=float(lune(*(z.cos() for z in args),*(z.sin() for z in args)))
        errors.append(abs(ref-polar(*angles)))
    print('cases',len(errors),'maximum absolute error',max(errors))
    if max(errors)>1e-10:
        raise ArithmeticError('spherical formula mismatch')
if __name__=='__main__':
    check()
