"""Reconstruct the four gamma intervals used in spatial.cpp with Arb.

Python 3.12 or later and python-flint 0.9.0. All arguments to tabulated
functions are dyadic. Check both endpoints of every last-place interval.
"""

from fractions import Fraction as Q
import math
from pathlib import Path
import re
from flint import arb, ctx

U = 1 << 44
CUTS = [0,5,10,40,None]  # divide finite values by 8


def require(good, label):
    if not good:
        raise ArithmeticError(label)


def directed(x):
    k = int((x * U).lower().floor().unique_fmpz())
    require(k > 0 and arb(k) <= x*U and x*U < k+1, "unique dyadic floor")
    return k


def table(bits):
    ctx.prec = bits

    def features(n):
        if n is None:
            return -1, arb(0), arb(0), arb(0)
        if n == 0:
            return 0, arb(1), arb(1), arb.const_euler()-1
        x = arb(n)/8
        survival = (-x).exp()
        p = survival*(1+x)
        v = p + survival*x*x/2
        j = (-x).ei()-survival-p*x.log()
        require(p.overlaps(x.gamma_upper(2)) and v.overlaps(x.gamma_upper(3)/2), "tails")
        return n*(U//8),p,v,j

    rows = []
    for left,right in zip(CUTS,CUTS[1:]):
        l,p,v,j = features(left)
        r,q,w,k = features(right)
        mass = p-q
        norm = v-w
        rows.append((l,r,directed(norm),directed(2*norm/mass),
                     directed(mass*((k-j)/(3*mass)).exp())))
    return rows


def verify():
    # Exp error on the reduced interval and the tail cutoff for phi.
    require(U * Q(5,8)**15 < math.factorial(15), "Taylor remainder")
    require(sum(Q(40**k,math.factorial(k)) for k in range(81)) > 841*U, "tail")
    rows = table(224)
    require(rows == table(320), "second precision")
    text = Path(__file__).with_name('spatial.cpp').read_text(encoding='ascii')
    records = re.search(r'const Stratum cuts\[\]\s*=\s*\{(.*?)\};', text, re.S)
    values = re.findall(r'\{\s*([-0-9, \n]+)\}', records[1])
    require([tuple(int(x) for x in v.split(',')) for v in values] == rows, "table")
    return rows


if __name__ == '__main__':
    print("Gamma intervals verified", verify())
