"""Planar lost-witness correction by affine arc lower sums."""
from best import U, PH, ceil, acoslo, overlap, constants, need
from math import isqrt
import sys
import json

def lens(s,h):
    return ceil(h*h,U)-overlap(U,h,s,2)
def cosine(s,h,t):
    return ceil((s*s+t*t-h*h)*U,2*s*t)
def lower(n=480,m=120):
    # x=i/(2n), radial spacing 10/(3n), t intervals over [1,1+b_lo]
    Q=10**22
    total=0
    for i in range(1,n):
        x=i*U//(2*n)
        X=ceil((i+1)*U,2*n)
        b=U-ceil(100*X,85)
        W=lens(U,U-100*x//85)
        rows=[]
        for k in range(m):
            t=U+k*b//m
            T=U+(k+1)*b//m
            D=acoslo(cosine(U,b,T))
            rows.append((t,T,D,T*T-t*t))
        for j in range(i):
            s=U+10*j*U//(3*n)
            R=U+10*(j+1)*U//(3*n)
            h=U+100*(s-U-X)//85
            H=U+ceil(100*(R-U-x),85)
            A=U+W+lens(R,H)
            alpha=PH-acoslo(((H*H-U*U-R*R)*U+2*R*U-1)//(2*R*U))
            pcs=[]
            z=cosine(s,h,U)
            for t,T,D,w in rows:
                nxt=cosine(s,h,T)
                gamma=min(alpha,acoslo(max(z,nxt)))
                z=nxt
                if D+gamma>alpha: pcs.append((D+gamma-alpha,w))
            if not pcs: continue
            # At angular excess y above alpha, overlap >=
            # sum w*(cut-y)_+ / (2*pi), with scaled shell weights.
            pcs.sort(reverse=True)
            pcs.append((0,0))
            mass=height=acc=0
            for k,(cut,w) in enumerate(pcs[:-1]):
                mass+=w
                width=cut-pcs[k+1][0]
                step=mass*width
                # lower V/A evaluated at midpoint in units U
                v=(2*height+step)*U//(4*PH*U*A)
                height+=step
                acc+=width*v*(40*U*U+70*U*v+105*v*v)
            inv=isqrt(Q**2*U**5//A**5)
            total+=(R*R-s*s)*inv*acc
    # 3 integral s ds, dx=1/(2n), mean of angles by 1/pi
    return 3*total*10**16//(4*n*Q*16*PH*U**5)
if __name__=="__main__":
    constants()
    n,m=map(int,sys.argv[1:] or (480,120))
    print(json.dumps(dict(n=n,m=m,numerator=lower(n,m),denominator=10**16)))
