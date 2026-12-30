"""Directed 3D overlap correction from spherical lunes. Requires python-flint."""
from flint import arb as A, ctx
import flint
import sys
ctx.prec=96
PI=A.pi()

def half_nearest():
    return (A(4)/3).gamma() / (2*(4*PI/3)**(A(1)/3))

def outside(s,h):
    # Volume of B(se,h) outside B(0,1), in units of 4pi/3.
    return h**3-(1+h-s)**2*(s*s+2*s*(1+h)-3*(1-h)**2)/(16*s)

def lune(a,b,c,sa,sb,sc):
    # cosines of cap radii alpha >= beta and center separation delta
    if c < a*b-sa*sb:
        return (1-b)/2
    if not (c>a*b-sa*sb and c<a*b+sa*sb):
        return A(0)
    # Interior case. Ambiguous signs or branch endpoints are discarded.
    x=((b-a*c)/(sa*sc)).acos()
    y=((a-b*c)/(sb*sc)).acos()
    z=((c-a*b)/(sa*sb)).acos()
    m=(a*x+b*(y-PI)+z)/(2*PI)
    return m if m.is_finite() and m>0 else A(0)

def bound(n):
    if n<2:
        raise ValueError('n must exceed one')
    a=A(7)/10
    dx=A(13)/(50*n)
    p=A(7)/3
    total=A(0)
    for i in range(1,n):
        x=i*dx
        b=1-x/a
        z=b-dx/a
        ds=x/((1-a)*n)
        dt=z/n
        witness=[]
        for j in range(1,n+1):
            t=1+j*dt
            dc=(1-(1+t*t-z*z)/(2*t))/n
            if not dc>0:
                continue
            weight=dc*(t**3-(t-dt)**3)/2
            cells=[]
            for k in range(1,n):
                c=1-k*dc
                cells.append((c,(1-c*c).sqrt()))
            witness.append((t,weight,cells))
        for j in range(n):
            s=1+j*ds
            S=s+ds
            h=z+(s-1)/a
            H=b+(S-1)/a
            ca=(S*S+1-H*H)/(2*S)
            if not 0<ca<1:
                raise ArithmeticError('cap radius')
            sa=(1-ca*ca).sqrt()
            m=A(0)
            for t,weight,cells in witness:
                cb=(s*s+t*t-h*h)/(2*s*t)
                if not ca<cb<1:
                    continue
                sb=(1-cb*cb).sqrt()
                m+=weight*sum(lune(ca,cb,c,sa,sb,sc) for c,sc in cells)
            D=1+outside(S,H)+outside(A(1),b)
            total+=(S**3-s**3)/3*p*D**(-p-1)*m
    return 4*dx*total

if __name__=='__main__':
    print('python-flint', flint.__version__,flush=True)
    q=half_nearest()
    print('Half mean nearest distance',q,flush=True)
    n=int(sys.argv[1]) if len(sys.argv)>1 else 40
    value=bound(n)
    print('3D cut',n,value,flush=True)
    if not q>A('0.27698013918254510235'):
        raise ArithmeticError('half nearest distance')
    if n==40 and not value>A('0.00058427090829792159'):
        raise ArithmeticError('overlap correction')
    if n==40: print('PASS cut>0.00058427090829792159 half>0.27698013918254510235')
