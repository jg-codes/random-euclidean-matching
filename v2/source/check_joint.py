"""Signed angular checks near spherical tangencies and degenerate caps.

Usage  python3 -B check_joint.py .
Needs the same paths as check_gain.py, NumPy and python-flint.
"""
from pathlib import Path
import sys
import itertools
from math import isqrt
from flint import arb,ctx
import numpy as np
from check_gain import angular,load
from gain_arb import joint

def main(folder):
    g=load(folder)
    U=g.U
    ctx.prec=128
    # Rational cosines with rational sine. The third cosine below is
    # exactly at the Gram determinant zero, then one integer step away.
    nodes=[0,3*U//5,4*U//5,U,7*U//25,24*U//25]
    cases=set()
    for a,b in itertools.product(nodes+[-x for x in nodes[1:]],repeat=2):
        v=(U*U-a*a)*(U*U-b*b)
        p=isqrt(v)
        if p*p!=v:raise ArithmeticError('root')
        for s in (-1,1):
            t,r=divmod(a*b+s*p,U)
            if r:raise ArithmeticError('tangency')
            for j in (-1,0,1):
                if -U<=t+j<=U:cases.update(itertools.permutations((a,b,t+j)))
    cases=sorted(cases)
    vals=np.asarray(cases)/U
    for d in (2,3):
        v=angular(d,vals)
        paper=np.array([g.angular(d,*xyz)/U for xyz in cases])
        indep=np.array([float(joint(d,*(arb(x)/U for x in xyz)).lower()) for xyz in cases])
        if not np.all(np.isfinite(v+paper+indep)):raise ArithmeticError('nonfinite')
        for name,val in [('gain.py',paper),('gain_arb.py',indep)]:
            k=np.argmax(val-v)
            print(d,name,len(cases),'largest excess',float(val[k]-v[k]),cases[k])
            if val[k]-v[k]>1e-8:raise ArithmeticError((d,name,cases[k],val[k],v[k]))

if __name__=='__main__':main(Path(sys.argv[1]).resolve())
