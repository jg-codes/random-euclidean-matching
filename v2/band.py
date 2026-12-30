"""Extra 3D angular band outside the archived spatial pair calculations.
Usage: python3 -B band.py . [n p m k ny g]
"""
from pathlib import Path
from fractions import Fraction
from hashlib import sha256
import sys, importlib.util
import flint
from flint import arb as A,ctx

PIN='ddfad4a8088becafadc2244dcb015733dcd9438badd4efd69a80195190e5e0b7'

def source(root):
    path=Path(root)/'pairs.py'
    if sha256(path.read_bytes()).hexdigest()!=PIN:raise RuntimeError('wrong pairs.py')
    spec=importlib.util.spec_from_file_location('paired',path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def compute(g,n,p,m,k,ny,ng):
    if min(n,p,m,k,ny,ng)<=0:raise ValueError('grid')
    a=A(3)/4
    B=A(8)/25
    o=A(1)
    totals=[A(0),A(0)]
    for i in range(n):
        x,X=B*i/n,B*(i+1)/n
        xweight=(X**3-x**3)/(3*a)
        b,bhi=1-X/a,1-x/a
        rows=list(g.competitors(3,a,X,m))
        for z,Z,zweight in g.grid(a,p,1):
            t,T=1-X*(1-z)/a,1-x*(1-Z)/a
            lo,hi=t.min(1-X),T.min(1-x)
            q=x*z.min(1-a)
            for h in range(ng):
                e,E=A(h)/ng,A(h+1)/ng
                r=b+e*(lo-b)
                R=bhi+E*(hi-bhi)
                D=1+X*Z.min(1-a)*E
                sep1=g.width(o,r,D)
                sep2=g.angle(o,r,o)
                sep3=g.angle(o,o,R)
                # Integrate the lower radial squared times band fraction.
                delta=lo-b
                band=(b*q*(E**2-e**2)+(2*delta*q+b*q**2)*(E**3-e**3)/3+delta*q**2*(E**4-e**4)/4)/4
                for kind in (1,2):
                    if kind==1:
                        l,L=t,T
                        levels=[b*j/ny for j in range(ny+1)]
                        levels.extend([b+(1+a)*(l-b)*j/2 for j in (1,2)])
                        f=g.ac(r/(2*L))
                        def measure(y):
                            w=g.angle(o,l,1+y)
                            return (1-g.union(3,w,f,sep1)).max(0)+(1-g.union(3,w,f,sep2)).max(0)
                    else:
                        l,L=1+x*(1-Z),1+X*(1-z)
                        c=b+(l-1)/a
                        levels=[c*j/ny for j in range(ny+1)]
                        def measure(y):
                            w=g.angle(o,l,1+y)
                            return (1-g.union(3,w,w,sep3)).max(0)
                    scores=g.scores(3,kind,a,B,o,o,l,L,r,R,b,rows,levels,k)
                    best=area=A(0)
                    for y,v in zip(levels,scores):
                        area+=(v-best).max(0)*measure(y)
                        best=best.max(v)
                    if not area.is_finite():raise ArithmeticError('nonfinite')
                    totals[kind-1]+=28*xweight*zweight*l**2*band*area/(a if kind==1 else o)
    return totals

if __name__=='__main__':
    g=source(sys.argv[1])
    ctx.prec=96
    grid=list(map(int,sys.argv[2:])) or [20,7,24,3,5,1]
    result=compute(g,*grid)
    print('grid',grid,'python-flint',flint.__version__)
    nums=[]
    for i,v in enumerate(result,1):
        if not (v>0 and v<1):raise ArithmeticError('invalid')
        nums.append(int((v*10**17).lower().floor().fmpz()))
        print('kind',i,'lower',nums[-1],'/',10**17,v)
    credit=Fraction(sum(nums),10**17)*Fraction('0.27698013918254510235')
    print('net increase',int(credit*10**17),'/',10**17)
