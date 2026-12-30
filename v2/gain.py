"""Directed extra contribution from the longest internal edge. Integer arithmetic.
The optional --simple path uses only pairwise independence and no angular primitive.
Run from this directory. See LONG_EDGE.md for the argument and rounding choices.
"""
import argparse, sys, json
from pathlib import Path
from math import isqrt
sys.path.insert(0,str(Path(__file__).resolve().parent))
from best import ceil, acoslo, U, PH, PL, cubert, need, overlap, constants
from triple import angular3, check_log
S=10**22

def angular(d,A,u,v,simple=False):
    # All three are U times LOWER cosine thresholds. Return floor at U.
    A,u,v=sorted(max(-U,min(U,i)) for i in [A,u,v])
    if A<=-U:return 0
    if d==2:
        f,g,h=[acoslo(-q)*U//PH for q in (A,u,v)]
        bound=f*max(0,g+h-U)//U
        if simple:return bound
        # The three thresholds give admissible fractions f,g,h. Work in half turns.
        t=U-f
        num=max(0,g+h-t)**2-max(0,abs(g-h)-t)**2-max(0,g+h+t-2*U)**2
        return max(bound,num//(4*U))
    bound=(U+A)*max(0,u+v)//(4*U)
    if simple:return bound
    C,D=-u,-v
    if C*U-A*D<=0 and (C*U-A*D)**2>=(U*U-A*A)*(U*U-D*D):
        return max(bound,((U-D)*(U+A)-(U+C)*min(U-D,U+A))//(4*U))
    return max(bound,angular3(A,C,D)//(4*U))

def expdown(e):
    v=max(0,S+e//65536)
    for _ in range(16):v=v*v//S
    return v

def shape(d,H,L):
    root=isqrt if d==2 else cubert
    out=[]
    for h in L:
        F=H[0][0]*U
        f=0
        for i in range(len(H)-2,-1,-1):
            v,w=H[i]
            f=max(f,ceil(U*h**4,(h+w)**4))
            F+=f*(H[i+1][0]-v)
        prefix=2*root(S**d*U**(3*d+1)//h**(3*d+1))
        expo=(92278400*h+3*d*(h*U-F))*S//(d*U*h)
        out.append((h,prefix,expo))
    return out

def moment(rates,q):
    # Lower bound in units S. Rate selection affects sharpness only.
    return max(pre*expdown(b-ceil(3*S*q,h))//S for h,pre,b in rates)

def parameters(d,r,R,t,T):
    a,c=(85,75) if d==2 else (75,66)
    def val(r,t):
        Y=min(2*c*U,(100+a)*U-a*r)
        mx=100*r+max(0,200*t-(200*U-100*r-Y))
        mz=Y+200*t
        return mx,mz
    def radii(v,h,upper):
        div=ceil if upper else int.__floordiv__
        e=v-a*h
        C=max(U,div(v,100))
        B=max(C,min(div(v,200-2*c),div(e,100-a)))
        def A(k):return min(B,max(C,div(min(v+2*c*k,2*e+2*a*k),200)))
        return C,B,A
    xlo=val(r,t)[0]; xhi=val(R,T)[0]
    zlo=val(R,t)[1]; zhi=val(r,T)[1]
    return a,c,xlo,xhi,radii(xlo,r,False),radii(xhi,R,True),radii(zlo,U,False),radii(zhi,U,True)

def shells(d,R,c,XL,XH,ZL,ZH,m):
    b=ZH[1]
    k0=50*U//c
    ret=[]
    for i in range(m+1):
        k=k0+(b-k0)*i*(i+2*m)//(3*m*m)
        x,z=XH[2](k),ZH[2](k)
        h=ceil(2*x**d+z**d,U**(d-1))-overlap(x,x,R,d)-overlap(x,z,U,d)
        lo=XL[2](k); lz=ZL[2](k)
        rot=ceil(R*U,6*lo)+ceil(U*U,6*isqrt(lo*lz))
        lin=(k*U*U//(3*z*PH) if d==2 else 3*k*U//(16*z))
        w=k**d*(U//2-rot+lin)//U**d
        need(w>=0 and h>0)
        ret.append((h,w))
    for j in range(m-1,-1,-1):
        ret[j]=(min(ret[j][0],ret[j+1][0]),ret[j][1])
    return ret

def radius_cells(B,C,n):
    if C>U:
        m=max(1,n//4)
        for i in range(m):
            yield U+(C-U)*i//m,U+(C-U)*(i+1)//m,True
    for i in range(n):
        yield C+(B-C)*i//n,C+(B-C)*(i+1)//n,False

def gain(d,n,m,j,simple=False):
    need(d in (2,3) and min(n,m,j)>=2)
    unit=isqrt(U**3//PH) if d==2 else cubert(3*U**4//(4*PH))
    tot=[0,0];count=0
    # Lower sum over rho,t,D. Omit t>2 and the first rho bin.
    for ri in range(1,n):
        r,R=ri*U//n,(ri+1)*U//n
        for ti in range(n):
            t=2*U*ti**2//n**2; T=2*U*(ti+1)**2//n**2
            a,c,x,X,XL,XH,ZL,ZH=parameters(d,r,R,t,T)
            C,B=XL[:2]
            if B<=U:continue
            table=shells(d,R,c,XL,XH,ZL,ZH,m)
            h0=table[0][0]
            rates=shape(d,table,[h0*ell//10 for ell in (9,13,19,28)])
            for l,h,core in radius_cells(B,C,j):
                if l>=h:continue
                q=0
                if not core:
                    k=min(h,max(0,ceil(200*h-x,2*c),ceil(100*h-x+a*r,a)))
                    q=ceil(k**d*(61 if d==2 else 11),(100 if d==2 else 16)*U**(d-1))
                # D in [l,h]. Excess of A_i(D) over D is nonincreasing.
                ey=max(0,XH[2](l)-l); ez=max(0,ZH[2](l)-l)
                u=(r*U//(2*h))-ceil(ey*(2*l+ey)*U,2*l*r)
                v=(U*U//(2*h))-ceil(ez*(2*l+ez),2*l)
                req=U+max(0,ceil(X-max((200-2*c)*l,(100-a)*l+a*r),200))
                A=(r*r+U*U-req*req)//(2*r)
                f=angular(d,A,u,v,simple)
                if f<=0:continue
                w=moment(rates,q)
                tot[int(not core)]+=unit*(R**d-r**d)*(T-t)*(h**d-l**d)*f*w
                count+=1
    den=S*U**(2*d+3)
    return dict(d=d,n=n,m=m,j=j,simple=simple,cells=count,
        core_floor=tot[0]*10**17//den,shell_floor=tot[1]*10**17//den,
        increment_floor=sum(tot)*10**17//den,denominator=10**17)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('d',type=int)
    p.add_argument('n',type=int)
    p.add_argument('m',type=int)
    p.add_argument('j',type=int)
    p.add_argument('--simple',action='store_true')
    args=p.parse_args()
    constants();check_log()
    print(json.dumps(gain(**vars(args))))
