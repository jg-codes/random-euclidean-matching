"""Independent geometric diagnostic of loss() with no effect on directed bounds.

Run python3 -B check_loss.py cover
The argv directory must contain bound.cpp and directed.hpp.
"""
from pathlib import Path
import tempfile
import subprocess
import sys
import hashlib
import numpy as np

WRAPPER=r'''
#define main archived_sweep_main
#include "bound.cpp"
#undef main
int main(){
    build_cost();
    prepare_cos();
    I p,r,l,k;
    while(std::cin>>p>>r>>l>>k){
        Ball P=ratio(p,1000),R=ratio(r,1000),L=ratio(l,1000),K=ratio(k,1000);
        Ball hi=loss(P,R,L,K,high(K/P));
        std::cout << hi.h << "\n";
    }
    return 0;
}
'''

pi=np.pi
def acos(x):return np.arccos(np.clip(x,-1,1))
def lens3(a,b,t):
    # Intersection of spherical caps centered t radians apart.
    sa,sb,st=np.sin(a),np.sin(b),np.sin(t)
    ca,cb,ct=np.cos(a),np.cos(b),np.cos(t)
    alpha=acos((cb-ca*ct)/(sa*st))
    beta=acos((ca-cb*ct)/(sb*st))
    gamma=acos((ct-ca*cb)/(sa*sb))
    raw=(pi-gamma-alpha*ca-beta*cb)/(2*pi)
    val=np.where(t>=a+b,0.,np.where(t<=abs(a-b),(1-np.maximum(ca,cb))/2,raw))
    return np.where(t+a+b>=2*pi,-(ca+cb)/2,val)

def probe(d,rows,nz=128,nc=48):
    # Active sphere at O. A moving test center p is uniform on the sphere of
    # radius P outside one other exclusion ball at distance L and radius R.
    # Integrate the *unconditional* loss (rejected centers contribute zero)
    # at radii t>P in B(p,k), contributed by that other ball.
    P,R,L,k=(rows.T[:,:,None]/1000)
    z,w=np.polynomial.legendre.leggauss(nz)
    z,w=(z+1)/2,w/2
    t=P+z*k
    alpha=acos((P*P+L*L-R*R)/(2*P*L))
    beta=acos((P*P+t*t-k*k)/(2*P*t))
    gamma=acos((t*t+L*L-R*R)/(2*t*L))
    if d==2:
        # Draw direction of q within blocker, p in an arc about q but
        # excluding the original blocker. Include wraparound at 2*pi.
        def remainder(theta):
            return np.maximum(0,beta+gamma-theta)**2-np.maximum(0,abs(beta-gamma)-theta)**2
        loss=(remainder(alpha)-remainder(2*pi-alpha))/(4*pi*pi)
    else:
        # Integrate over polar angle of p. Conditional loss equals the
        # intersection of witness and blocker direction caps.
        loss=np.zeros_like(t)
        lo=np.maximum(alpha,0.)
        hi=np.minimum(pi,beta+gamma)
        for sublo,subhi in ((lo,np.maximum(lo,np.minimum(hi,abs(beta-gamma)))),
                            (np.maximum(lo,abs(beta-gamma)),hi)):
            nodes,weights=np.polynomial.legendre.leggauss(nc)
            span=np.maximum(0.,subhi-sublo)
            for x,v in zip(nodes,weights):
                phi=sublo+span*(1+x)/2
                with np.errstate(divide='ignore',invalid='ignore'):
                    lens=lens3(beta,gamma,phi)
                loss+=np.where(span>0,lens*span*np.sin(phi)*v/4,0.)
    return (loss*w*d*(t/k)**(d-1)).sum(axis=1)


def main(root):
    rng=np.random.default_rng(12812575)
    for name in ('bound.cpp','directed.hpp'):
        print(name,hashlib.sha256((root/name).read_bytes()).hexdigest())
    p=rng.integers(1000,2501,size=800)
    l=rng.integers(100,2001,size=len(p))
    r=np.maximum(1000,rng.integers(np.maximum(abs(p-l),700),p+l+100))
    k=rng.integers(400,p+1)
    rows=np.column_stack((p,r,l,k))
    extra=np.array([(p,r,l,k) for p in (1000,1100,1250) for r in (1000,1100,1250)
                    for l in (1000,1300,1450,1700,1900,1999,2000) for k in (700,p)])
    rows=np.concatenate([rows,extra])
    inp=''.join(' '.join(map(str,row))+'\n' for row in rows)
    with tempfile.TemporaryDirectory() as work:
        for d in (2,3):
            exe=Path(work)/'check'
            subprocess.run(['g++','-std=c++20','-O1','-I',str(root),f'-DDIM={d}',
                            '-x','c++','-','-o',str(exe)],input=WRAPPER,text=True,check=True)
            out=subprocess.run([exe],input=inp,capture_output=True,text=True,check=True)
            upper=np.array(list(map(int,out.stdout.splitlines())))/2**44
            direct=np.concatenate([probe(d,sub) for sub in np.array_split(rows,6)])
            if not np.all(np.isfinite(direct)):raise ArithmeticError('nonfinite')
            excess=direct-upper
            positive=direct>1e-7
            worst=np.argmax(excess)
            wr=np.argmax(np.where(positive,direct/upper,0.))
            print("largest ratio row",rows[wr],"direct",direct[wr],"bound",upper[wr])
            print(d,len(rows),'tau<0',int(np.count_nonzero(rows[:,0]**2+rows[:,1]**2<rows[:,2]**2)),
                'nontrivial',int(np.count_nonzero(positive)),'largest measured/direct bound',round(float((direct[positive]/upper[positive]).max()),7),
                'max excess',float(excess[worst]))
            if excess[worst]>1e-7:raise ArithmeticError((rows[worst],upper[worst],direct[worst]))
if __name__=='__main__':main(Path(sys.argv[1]).resolve())

