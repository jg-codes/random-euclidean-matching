"""Exact-rate lookup and lower sum for layers.cpp. Run from this directory."""
from decimal import Decimal
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import subprocess
import sys
from flint import arb as A,ctx

D=1024
MAXVOL=64*D
SCALE=1<<28
COEFF={2:F(105,128),3:F(478731104759,10**12)}
BASE={2:F("0.28262688617876009217519"),
      3:F("0.3001944878351022327707387016144196015")}
DEN=1<<(36*2+17+28)


def check_constants():
    ctx.prec=160
    assert A.pi()>A(157)/50 and A.pi()<A(22)/7
    g=(4+A(1)/3).gamma()/(12*(4*A.pi()/3)**(A(1)/3))
    assert g>A(COEFF[3].numerator)/COEFF[3].denominator


def rates(d):
    m=4*d+1
    top=D**m*SCALE**d
    out=[0]*D
    for i in range(D,MAXVOL+1):
        den=i**m
        # The floating root only proposes the integer, then both directed
        # comparisons are performed exactly. Floor includes equality.
        f=int((top/den)**(1/d))
        if (f+1)**d*den<=top:f+=1
        if f**d*den>top:f-=1
        assert f**d*den<=top<(f+1)**d*den
        out.append(f)
    return out


def cosines(n=1024):
    for k in range(n+1):
        if k in (0,n//2,n):
            yield (1-2*k//n)*(1<<24)
        else:
            x=(A.pi()*k/n).cos()*(1<<24)
            y=int(x.floor().unique_fmpz())
            assert y<x<y+1
            yield y


def evaluate(d,n):
    table=rates(d)+list(cosines())
    charge=subprocess.check_output([Path("tmp/layers"),str(d),str(n)],
        input="\n".join(map(str,table)),text=True)
    records=[r.split() for r in charge.splitlines()]
    assert len(records)==3
    assert records[0][0]=="outer" and records[1][0]=="inner"
    assert records[2][0]=="combined"
    assert int(records[0][-1])+int(records[1][-1])==int(records[2][-1])
    return records


def floor(x,k=17):
    return str(Decimal(int(x*10**k))/Decimal(10**k))


if __name__=="__main__":
    assert __debug__
    d,n=map(int,sys.argv[1:])
    check_constants()
    print("dimension",d,"subdivisions",n,"coefficient",COEFF[d],"denominator",DEN)
    for row in evaluate(d,n):
        amt=COEFF[d]*int(row[-1])/DEN
        print(*row,"floor",floor(amt))
    print("conditional plus base floor",floor(BASE[d]+amt,12))
