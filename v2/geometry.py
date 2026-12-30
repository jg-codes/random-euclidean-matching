"""Finite exact audit. Integers store physical lengths multiplied by 200.

The family is exhaustive for small integer lines and excludes ties. The
additional Pythagorean clouds are constructed from integral right triangles.
All distances for input tuples must be exact integers. No geometry code
from the target implementation is imported.
"""
from functools import lru_cache
from itertools import combinations
from math import isqrt
from collections import Counter


def metric(cloud):
    def length(x,y):
        q=sum((a-b)**2 for a,b in zip(x,y))
        r=isqrt(q)
        if r*r!=q:raise ValueError("integral distances required")
        return r
    return tuple(tuple(length(x,y) for y in cloud) for x in cloud)

def require(ok, message):
    if not ok: raise ArithmeticError(message)


def solve(D,a,c,spatial,mutant='standard'):
    # a and c are percentages. Exclude ties, and handle all even n>=4.
    n=len(D)
    V=tuple(range(n))
    require(n>=4 and n%2==0 and len({D[i][j] for i,j in combinations(V,2)})==n*(n-1)//2, 'ties or n')
    nb=lambda u: [v for v in V if u!=v]
    nn=[min(nb(i),key=lambda j:D[i][j]) for i in V]
    r=[D[i][nn[i]] for i in V]
    O=lambda u,v:100*D[u][v]+a*(r[u]-r[v])
    old=[min(2*c*r[i],min(O(i,j) for j in nb(i))) for i in V]
    improved=mutant in ('compensated','asymmetric','symmetric')
    active={}
    needed={}
    for i,j in combinations(V,2):
        if nn[i]!=j or nn[j]!=i: continue
        rest=tuple(k for k in V if k!=i and k!=j)
        sep=lambda k:min(D[i][k],D[j][k])
        z=min(rest,key=sep)
        L=sep(z)
        Z=min(D[z][k] for k in rest if k!=z)
        Y=min(2*c*L,(100+a)*L-a*r[i])
        if 100*Z>=Y: active[i,j,z]=(L,Y,Z)
        for k in rest:
            for v in (i,j):
                release=100*Z<Y
                if spatial or mutant=='all' or improved:
                    release |= (Z<2*L-r[i] or mutant=='no_threshold') and (k!=z or mutant=='no_z_exception' or improved)
                if mutant=='all':release=True
                if release: needed[k,v]=200*D[k][v]-100*r[v]
    def t(i,j):return needed.get((i,j),O(i,j))
    def marked(i,j):return nn[i]==j or nn[j]==i
    def score(i,f):return min(2*c*r[i],min(f(i,j) for j in nb(i)))
    F=[min(2*c*r[i],min(t(i,j) for j in nb(i) if marked(i,j))) for i in V]
    def price(i,j):
        if (not spatial and not improved) or (marked(i,j) and mutant!='unmark'):return t(i,j)
        return max(t(i,j),min(100*D[i][j],200*D[i][j]-F[j]))
    y=[score(i,price) for i in V]
    stats=Counter(cases=1,active=len(active),increases=sum(yi>oi for yi,oi in zip(y,old)),directed_releases=len(needed))
    failures=[]
    if any(y[i]<old[i] for i in V):failures.append('nonmonotone')
    if any(y[i]+y[j]>200*D[i][j] for i,j in combinations(V,2)):failures.append('edge')
    if any(nn[nn[i]]==i and y[i]!=100*r[i] for i in V):failures.append('mutual')
    if any(y[i]>F[i] for i in V):failures.append('marked')
    paid=y.copy()
    if improved:
        for (i,j,z),(L,Y,Z) in active.items():
            surplus=max(0,y[z]-100*Z)
            stats['surplus']+=int(surplus>0)
            stats['clipped']+=int(y[z]>Y)
            paid[z]=min(Y,y[z])+surplus
            require(paid[z]>=old[z], 'lost ordinary vertex price')
            require(paid[z]<=y[z], 'compensation overspend')
    baseline=0
    guarded=0
    claimed=0
    # Stronger premise than the sweep. Give every edge its true outside
    # vertex nearest distance and the cap + ordinary test toward this i.
    # This dominates the layers certified by the sweep sufficient event.
    for (i,j,z),(L,Y,Z) in active.items():
        others=[p for p in V if p not in (i,j,z)]
        sig=200*L-100*r[i]-Y
        if y[z]>Y and not improved:failures.append('z')
        def guard(k,mode):
            def value(p):
                d=200*D[k][p]
                if mode=='new':upper=y[p]
                else:
                    # At a single edge, the sweep can use only the opposite
                    # triple vertex itself or another outsider as witness.
                    R=r[p] if mode=='base' else min([D[k][p]]+[D[p][q] for q in others if p!=q])
                    upper=min(2*c*R,d//2+a*(R-r[k]))
                charge=min(d//2 if mutant!='no_half' else d,d-upper)
                return max(0,charge-(Y if k==z else 100*r[i]))
            return min(value(p) for p in others)
        def payment(mode,asym=None):
            if asym is None:asym=mutant in ('asymmetric','symmetric')
            # If only endpoint i leaves, the other two vertices use j-z.
            # The longest-edge gain is allowed only at the opposite vertex.
            x=200*(D[j][z]-L) if asym else 0
            w=200*(D[i][z]-L) if asym else 0
            if mutant=='symmetric' and asym:x=w=max(x,w)
            return min(guard(z,mode),sig+min(guard(i,mode)+x,guard(j,mode)+w))
        if mutant=='asymmetric':
            stats['longer_edge']+=int(payment('sweep')>payment('sweep',False))
        baseline+=payment('base')
        if improved and y[z]>100*Z:
            require(payment('base')<=100*Z-Y,'sweep cap at nearest outer edge')
            require(paid[z]+payment('base')<=y[z], 'dropped triple transfer')
            guarded+=payment('base')
        else:
            guarded+=payment('new')
        claimed+=payment('sweep')
        if payment('sweep')>payment('base'):failures.append('inclusion')
        if payment('base')>payment('new') and not (improved and y[z]>100*Z): failures.append('credit')
        stats['strictly_active']+=int(payment('sweep')>0)
        stats['partially_released']+=int(Z<2*L-r[i])
    @lru_cache(None)
    def opt(U):
        if not U: return 0
        return min(D[U[0]][j]*200+opt(tuple(k for k in U[1:] if k!=j)) for j in U[1:])
    optimum=opt(V)
    if sum(paid)+guarded>optimum:failures.append('guarded_total')
    if sum(paid)+baseline>optimum:failures.append('base_total')
    if sum(paid)+claimed>optimum:failures.append('sweep_total')
    return stats,sorted(set(failures)),dict(prices=paid,baseline=baseline,guarded=guarded,sweep=claimed,optimum=optimum)


def lines(n,span):
    for ns in combinations(range(1,span+1),n-1):
        p=(0,)+ns
        if len({j-i for i,j in combinations(p,2)})==n*(n-1)//2:
            yield tuple((i,) for i in p)


def plane_clouds():
    # Place one vertex at (0,h) and five on the x axis.
    for h in (24,30,36,48):
        roots=pythagorean_abscissas(h)
        for xs in combinations(sorted(roots),5):
            cloud=tuple((x,0) for x in xs)+((0,h),)
            D=metric(cloud)
            if len({D[i][j] for i,j in combinations(range(6),2)})==15: yield D

def pythagorean_abscissas(h):
    # (hypotenuse-x)(hypotenuse+x)=h^2.
    return {s*(h*h//p-p)//2:(h*h//p+p)//2
            for p in range(1,h+1) if h*h%p==0 and (h*h//p-p)%2==0 for s in (-1,1)}

def space_clouds():
    # Four points on the x axis, two at (0,a,0), (d,b cos(t),b sin(t)).
    # Choose the last mutual distance strictly within its allowable interval.
    for a,b in combinations([12,24,30,36,48,60,72,84,90,120,168,180,210,240,252,360],2):
        A,B=map(pythagorean_abscissas,(a,b))
        counts=Counter(x-y for x in A for y in B)
        for d,count in sorted(counts.items()):
            if count<4 or d<=0:continue
            for xs in combinations(sorted(x for x in A if x-d in B),4):
                known=[abs(i-j)for i,j in combinations(xs,2)]+[A[i] for i in xs]+[B[i-d] for i in xs]
                if len(set(known))!=14: continue
                lo,hi=isqrt(d**2+(a-b)**2)+1,isqrt(d**2+(a+b)**2-1)
                if hi<lo:continue
                for m in sorted(set([lo,hi,(lo+hi)//2])):
                    if m in known: continue
                    require(d*d+(a-b)**2<m*m<d*d+(a+b)**2,'invalid third dimension')
                    D=[[abs(i-j)for j in xs]+[A[i],B[i-d]] for i in xs]
                    D.append([A[i]for i in xs]+[0,m])
                    D.append([B[i-d]for i in xs]+[m,0])
                    yield D


def stress():
    controls={'symmetric':((0,2,3,7),1204,1200),
              'no_threshold':((0,4,7,12),1810,1800),
              'unmark':((0,2,5,9,15,23),2825,2800),
              'no_z_exception':((0,9,24,44,60,71),8025,8000),
              'no_half':((0,1,3,10,15,21),3276,2800)}
    for mode,(xs,want,best) in controls.items():
        D=metric([[x] for x in xs])
        stats,failures,detail=solve(D,75,66,True,mode)
        total=sum(detail['prices'])+detail['sweep']
        require((total,detail['optimum'])==(want,best) and 'sweep_total' in failures,(mode,detail))
        for version in ('standard','compensated','asymmetric'):
            _,failures,working=solve(D,75,66,True,version)
            require(not failures,(version,failures,working))
        print('REJECT',mode,xs,'invalid',total,'best',best,'asymmetric',sum(working['prices'])+working['sweep'],'scale 200')

def run(clouds,a,c,spatial,name):
    checks={k:Counter() for k in ('standard','compensated','asymmetric')}
    for D in clouds:
        for version,counts in checks.items():
            stats,failures,detail=solve(D,a,c,spatial,version)
            require(not failures,(D,a,c,version,failures,detail))
            counts+=stats
    for version,counts in checks.items():
        print('PASS',name,a,c,version,dict(counts))
    return checks['compensated']

if __name__=='__main__':
    stress()
    for a,c,spatial in [(85,75,False),(75,66,True)]:
        for n, span in [(4,16),(6,22)]:
            run((metric(cloud) for cloud in lines(n,span)),a,c,spatial,f'line-{n}-{span}')
        if spatial:run(space_clouds(),a,c,spatial,'space')
        else:run(plane_clouds(),a,c,spatial,'plane')
