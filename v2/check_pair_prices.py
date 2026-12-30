"""Finite numerical audits of the modified vertex prices and active triples.

Uses all triples and a subset dynamic program for the matching optimum.
Independent of all integration code. No statistical outputs enter the bound.
"""
from functools import lru_cache
from itertools import combinations
import numpy as np

def require(condition):
    if not condition:raise ArithmeticError("price or identification check")

def trial(points,a,c,rng):
    n=len(points)
    D=np.linalg.norm(points[:,None,:]-points[None,:,:],axis=-1)
    np.fill_diagonal(D,np.inf)
    r=D.min(axis=1)
    f=D.argmin(axis=1)
    mutual=f[f]==np.arange(n)
    active=[]
    release=mutual.copy()
    allids=np.arange(n)
    for tri in combinations(range(n),3):
        ii,jj=tuple(zip(*combinations(tri,2)))
        sides=D[ii,jj]
        i,j,k=np.argsort(sides)
        x,y,z=ii[i],jj[i],sum(tri)-ii[i]-jj[i]
        V=np.setdiff1d(allids,tri)
        if D[np.ix_(tri,V)].min()<=sides[j]:continue
        if D[x,z]>D[y,z]:x,y=y,x
        r0,L=sides[i],sides[j]
        Y=min(((1+a)*L-a*r0)/2,c*L)
        if D[z,V].min()<2*Y:continue
        release[[x,y]]=False
        active.append((x,y,z,V,Y))

    for v in allids[mutual]:
        w=f[v]
        outsiders=np.setdiff1d(allids,[v,w])
        d=np.minimum(D[v,outsiders],D[w,outsiders])
        q=outsiders[d.argmin()]
        L=d.min()
        limit=min((1+a)*L-a*r[v],2*c*L)
        require(release[v]==(D[q,outsiders].min()<limit))

    aij=(D+a*r[:,None]-a*r)/2
    old=np.minimum(c*r,aij.min(axis=1))
    new=np.minimum(c*r,np.where(release,D-r/2,aij).min(axis=1))
    tol=1e-10
    require(np.all(new>=old-tol) and np.all(new<=c*r+tol))
    require(np.all(new[mutual]<=r[mutual]/2+tol))
    slack=D-new[:,None]-new
    require(slack.min()>=-tol)
    lb=new.sum()
    for x,y,z,V,Y in active:
        require(new[z]<=Y+tol)
        G=[]
        for i in [x,y,z]:
            require(np.all(new[V]<=aij[V,i]+tol))
            G.append(max(0,(np.minimum(D[i,V]/2,D[i,V]-new[V])-new[i]).min()))
        lb+=min(G[-1],min(G[:2])+D[x,z]-r[x]/2-Y)

    @lru_cache(None)
    def minimum(ids):
        if not ids:return 0.
        i=ids[0]
        return min(D[i,j]+minimum(ids[1:t]+ids[t+1:]) for t,j in enumerate(ids[1:],1))
    require(lb<=minimum(tuple(range(n)))+tol)

    # Reconstruct the ordinary failures at a price-increment layer.
    # Check uniqueness of the selected pair and first outsider.
    cases=[0,0,0]
    for u in allids[new>old+tol]:
        x=(old[u]+new[u])/r[u]-1
        b=1-x/a
        e=f[u]
        bad=allids[(r/r[u])>b+(D[u]/r[u]-1)/a]
        require(len(bad)>=1 and np.all(release[bad]))
        v=bad[D[u,bad].argmin()]
        w=f[v]
        if len(set(bad)-{v,w}):continue
        if v!=e:
            require(r[e]<=b*r[u]+tol)
            cases[0]+=1
        else:
            outsiders=np.setdiff1d(allids,[v,w])
            q=outsiders[np.minimum(D[v,outsiders],D[w,outsiders]).argmin()]
            if q==u:cases[2]+=1
            else:cases[1]+=1
    return np.array([len(active),*cases])

if __name__=="__main__":
    rng=np.random.default_rng(20261230)
    for d,a,c in [(2,.85,.75),(3,.75,.66)]:
        counts=np.zeros(4,dtype=int)
        for rep in range(120):
            for n in (6,8,10,12):
                counts+=trial(rng.random((n,d)),a,c,rng)
        require(np.all(counts>0))
        print("PASS",d,"active triples and isolated-pair increment types",*counts,flush=True)
