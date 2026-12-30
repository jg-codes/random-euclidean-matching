"""Shared 3D half-nearest mean and volume routines."""
from flint import arb as A, ctx
ctx.prec=96
PI=A.pi()

def half_nearest():
    return (A(4)/3).gamma() / (2*(4*PI/3)**(A(1)/3))

def outside(s,h):
    # Volume of B(se,h) outside B(0,1), in units of 4pi/3.
    return h**3-(1+h-s)**2*(s*s+2*s*(1+h)-3*(1-h)*(1-h))/(16*s)
