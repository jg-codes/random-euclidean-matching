"""Directed integral on the additional active-third strip.

Run python3 -B strip.py . [n p m k ny nz nr].
Only the geometry of PAIRS.md event 2 is reused. Two new coordinates
integrate a disjoint strip, and the original scripts are left unchanged.
"""
from pathlib import Path
import importlib.util
import hashlib
from fractions import Fraction
import sys
import json
from flint import arb as A,ctx
import flint

PIN='ddfad4a8088becafadc2244dcb015733dcd9438badd4efd69a80195190e5e0b7'
def load(root):
    path=Path(root)/'pairs.py'
    if hashlib.sha256(path.read_bytes()).hexdigest()!=PIN:raise RuntimeError('unrecognized pairs.py')
    spec=importlib.util.spec_from_file_location('pair_geometry',path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def compute(g,d,n,p,m,k,ny,nz,nr):
    if min(n,p,m,k,ny,nz,nr)<1:raise ValueError('grid')
    an,bn={2:(85,50),3:(75,32)}[d]
    a=A(an)/100
    B=A(bn)/100
    O=A(1)
    total=A(0)
    for i in range(n):
        x=B*i/n
        X=B*(i+1)/n
        xweight=(X**3-x**3)/(3*a)
        rows=list(g.competitors(d,a,X,m))
        b=1-X/a
        for j in range(p):
            z=(1-a)*j/p
            Z=(1-a)*(j+1)/p
            zweight=(Z-z)*(1-a-(z+Z)/2)
            v=1+x*(1-Z)
            V=1+X*(1-z)
            kmin=b+(v-1)/a
            levels=[kmin*h/ny for h in range(ny+1)]
            for h in range(nr):
                lo=1-X*(1-z-(1-a-z)*h/nr)/a
                hi=1-X*(1-z-(1-a-z)*(h+1)/nr)/a
                rr=1-x*(1-Z-(1-a-Z)*(h+1)/nr)/a
                D=O
                E=g.exposure(d,2,O,lo,rr,v,V,D,levels,nz)
                scores=g.scores(d,2,a,B,O,O,v,V,lo,rr,b,rows,levels,k)
                if not all(q.is_finite() for q in E+scores):raise ArithmeticError('nonfinite')
                best=area=A(0)
                for q,u in zip(scores,E):
                    area+=(q-best).max(0)*u
                    best=best.max(q)
                mean=(lo+hi)/2 if d==2 else (lo*lo+lo*hi+hi*hi)/3
                total+=xweight*zweight*v**(d-1)*mean*area/nr
    return (d+1)*(2*d+1)*total

def main():
    g=load(sys.argv[1])
    grid=list(map(int,sys.argv[2:])) or [32,10,36,4,8,16,1]
    ctx.prec=96
    for d in (2,3):
        value=compute(g,d,*grid)
        if not (value>0 and value<1):raise ArithmeticError('domain')
        numerator=int((value*10**17).lower().floor().fmpz())
        mult={2:'0.25',3:'0.27698013918254510235'}[d]
        absolute=Fraction(numerator,10**17)*Fraction(mult)
        print(json.dumps(dict(d=d,grid=grid,flint=flint.__version__,arb=str(value),layer_numerator=numerator,
                              denominator=10**17,absolute_numerator=int(absolute*10**17))),flush=True)
if __name__=='__main__':main()
