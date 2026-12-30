"""Independent integer lower sum for the spatial repeated-failure term."""
from fractions import Fraction as Q
from math import isqrt
from best import cubert
U=10**14
a=Q(7,10)
n=160
dx=Q(13,50*n)
dr=dx/(1-a)
def down(f):
    return int(U*f)
def up(f):
    return -((-U*f)//1)
def volume(r,x):
    h=(r-1+a-x)/a
    return h**3-(1+h-r)**2*(r*r+2*r*(1+h)-3*(1-h)**2)/(16*r)
def floorpow(z):
    return cubert(U**13//z**10)
def evaluate():
    total=0
    for i in range(1,n):
        x=i*dx
        b=1-x/a
        W=down(volume(1,x+dx))
        C=1-(b-dx/a)**2/4
        previous=[]
        for j in range(1,i+1):
            r=1+j*dr
            h=(r-1+a-x)/a
            t=(r*r+1-h*h)/(2*r)
            V=up(volume(r,x))
            scale=(r**3-(r-dr)**3)/3
            k=Q(isqrt(down(U*(1-t*t)))+1,U)
            left=down(scale*max(0,(1+t)/2-k*b/9))
            right=down(scale*max(0,t-k*b/9))
            previous.append((left,V+up(C*(r**3-1))))
            for m,(L,Y) in enumerate(previous,1):
                q=U+V+Y
                total+=(1 if j==m else 2)*L*right*(floorpow(q)-floorpow(q+W)-1)
    return 14*dx*total/U**3
if __name__=="__main__":
    x=evaluate()
    print(x, float(x))
    if x<=Q('0.00262562335'): raise ArithmeticError
