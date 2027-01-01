"""Independent finite tests for both new payments, in exact metric units.

Uses the definitions in GUARD.md and SHIFT.md. The test
targets the new inequalities before integration and deliberately breaks
both witness safeguards. It does not import either lower-sum program.
"""
from functools import cache
from itertools import combinations
from math import isqrt
from collections import Counter
import random

RNG=random.Random(741073)
TICK=400
ONE=10000*TICK
stats=Counter()


def distances(coords):
    def metric(x,y):
        a=sum((i-j)**2 for i,j in zip(x,y))
        # Rounding a metric upward to an integer preserves its triangle inequality.
        return (1+isqrt(a-1))*TICK if a else 0
    return [[metric(x,y) for x in coords] for y in coords]


def price_problem(D,d):
    a,c=(85,75) if d==2 else (75,66)
    n=len(D)
    V=range(n)
    pairs=list(combinations(V,2))
    nbr=[sorted([j for j in V if i!=j],key=D[i].__getitem__) for i in V]
    m=[r[0] for r in nbr]
    h=[D[i][m[i]] for i in V]
    caps=[x*c//100 for x in h]
    def ordinary(i,j):
        return (100*D[i][j]+a*(h[i]-h[j]))//200
    T=[[ordinary(i,j) for j in V] for i in V]
    active=[]
    for i,j in pairs:
        if m[i]!=j or m[j]!=i:continue
        L,x,z=min((D[v][q],v,q) for v in [i,j] for q in V if q not in [i,j])
        y=i+j-x
        r=D[x][y]
        Z,q=min((D[z][v],v) for v in V if v not in (x,y,z))
        Y=min(c*L//100,(100*L+a*(L-r))//200)
        if Z<2*L-r:
            for candidate in V:
                if candidate in (i,j):continue
                for v in (i,j):
                    u=D[candidate][v]-r//2
                    if d==2 and Z>=2*Y and candidate!=z:
                        u=max(T[candidate][v],min(u,D[candidate][z]-Z//2))
                    T[candidate][v]=u
        if Z>L:active.append((x,y,z,q,Y))
    def marked(i,j):return m[i]==j or m[j]==i
    marked_caps=[min([caps[i]]+[T[i][j] for j in nbr[i] if marked(i,j)]) for i in V]
    def test(i,j):
        if marked(i,j):return T[i][j]
        return max(T[i][j],min(D[i][j]//2,D[i][j]-marked_caps[j]))
    prices=[min([caps[i]]+[test(i,j) for j in nbr[i]]) for i in V]
    assert all(prices[i]+prices[j]<=D[i][j] for i,j in pairs)
    def layer_max(x,y,z,q,Y):
        A={x,y,z}
        def guard(i,j):
            price=min([caps[j]]+[ordinary(j,k) for k in (A if d==2 else [i])])
            return min(D[i][j]//2,D[i][j]-price)
        r=D[x][y]
        return max(0,min(min(guard(z,j),guard(x,j)+D[y][z]-r,
                             guard(y,j)+D[x][z]-r)-Y for j in V if j not in A))
    def fits(triple,budget,disable):
        x,y,z,q,Y=triple
        L=D[x][z]
        r=D[x][y]
        R=D[z][q]
        w=m[q]
        S=h[q]
        fixed={x,y,z,q,w}
        if len(fixed)!=5 or R==budget or R<=L or S>=R or budget<=L:return
        P=max(r,budget-2*(L-r))
        X=max(L,min(-(-50*P//(100-c)),-(-(100*P-a*r)//(100-a))))
        B=min(-(-50*budget//(100-c)),-(-(100*budget-a*L)//(100-a)))
        if R>budget:
            kind="outer"
            if budget<=2*Y or R>=B or a*(S-L)<=100*(R-budget) or c*S<=50*(2*R-budget):return
            J=max(L,S,R-(L-r))
            if d==2:J=max(J,2*R-budget-a*(S-r)//100+1)
            M=max(budget,(budget+S)//2)
            Q=S
            T=2*(S-R)+budget if disable!="h" else 0
        else:
            kind="inner"
            if 2*R<=budget:return
            if min(2*c*L//100,2*L-r,2*R-S)>=budget and disable!="guard":return
            K=R if 2*c*R>=100*budget else budget
            E=max(S//2,(100-c)*K//100,S-R+budget//2)
            J=max(L,S,budget//2+S-E-(L-r))
            M=max(K,(budget+S)//2)
            if R<2*L-r:X=max(X,-(-50*P//(100-c)))
            Q=R
            T=K
            if S>2*R-budget:T=max(T,-(-50*(2*S-2*R+budget)//(100-c)))
        if min(D[x][q],D[y][q])<J or min(D[i][w] for i in [x,y,z])<M:return
        for other in V:
            if other in fixed:continue
            if D[z][other]<B or min(D[x][other],D[y][other])<X:return
            if D[q][other]<Q or D[w][other]<T:return
        return kind
    @cache
    def exact(mask):
        if not mask:return 0
        i=mask.bit_length()-1
        tail=mask^(1<<i)
        return min(D[i][j]+exact(tail^(1<<j)) for j in range(i) if tail>>j&1)

    def verify(disable=None):
        exit_price=list(prices)
        blocks=[]
        value=sum(prices)
        cuts=[]
        changed=set()
        taken=0
        for triple in active:
            x,y,z,q,Y=triple
            r=D[x][y]
            R=D[z][q]
            old=layer_max(*triple)
            third=prices[z]
            if R>=2*Y:
                third=min(Y,third)+max(0,third-R//2)
            else:
                assert old==0
            assert third+old<=max(prices[z],R//2)
            best=max(prices[z],third+old)
            mode=None
            for b in ([ONE] if disable in ("transfer","tag","guard") else [ONE,ONE*9//10,ONE*11//10]):
                kind=fits(triple,b,disable)
                if kind:
                    if kind=="outer":
                        assert Y+old<b//2<R//2
                    elif disable!="guard":
                        assert b//2>max(prices[z],R//2)
                    elif b//2<=prices[z]:
                        assert prices[z]-third==old and b//2>R//2
                        stats[d,"duplicate"]+=1
                    stats[(d,kind)]+=1
                    if b//2>best:
                        best=b//2
                        mode=kind
            value+=best-prices[z]
            if mode is None:
                if best==prices[z]:continue
                az=min(Y,prices[z])+old
                assert az==best
                level=Y+old
            else:
                level=az=best
                taken+=1
                if R<2*Y:stats[d,"formerly inactive"]+=1
                if mode=="inner":
                    w=m[q]
                    S=D[q][w]
                    assert m[w]==q and not ({q,w}&changed)
                    changed.update([q,w])
                    if S>2*(R-level):
                        stats[d,"moved"]+=1
            ax=max(r//2,r+level-D[y][z])
            ay=max(r//2,r+level-D[x][z])
            block={x,y,z}
            exit_price[x],exit_price[y],exit_price[z]=ax,ay,az
            claim=r+best
            if mode=="inner":
                K=R if c*R>=100*level else 2*level
                exit_price[q]=S//2
                exit_price[w]=S//2 if disable=="transfer" else max(S//2,(100-c)*K//100,S-R+level)
                block.update([q,w])
                claim+=S
            blocks.append((block,claim))
        if taken>1:stats[d,"simultaneous"]+=1
        # The tagged time starts when some site can reach all the others.
        components=[{i} for i in V]
        for x,y in sorted(pairs,key=lambda p:D[p[0]][p[1]]):
            if y in components[x]:continue
            S=components[x]|components[y]
            for i in S:components[i]=S
            if len(S)<5 or len(S)%2==0:continue
            begin=max(D[x][y]//2,max(max(caps[i],D[i][nbr[i][2]]//2) for i in S))
            if disable!="tag":
                begin=max(begin,c*min(max(D[i][j] for j in S) for i in S)//100)
            end=min(min(D[i][j]//2,D[i][j]-caps[j]) for i in S for j in V if j not in S)
            if end>begin:
                stats[(d,"larger")]+=1
                cuts.append((S,end-begin))
                value+=end-begin
        assigned=set()
        label=list(V)
        excess=0
        total=sum(w for _,w in cuts)
        def local(v):
            # Enumerate all partial matchings. A site may take its exit.
            if not v:return 0
            i=min(v)
            rem=v-{i}
            return min([exit_price[i]+local(rem)]+[D[i][j]+local(rem-{j}) for j in rem])
        for block,claim in blocks:
            assert not assigned&block
            assigned.update(block)
            for i in block:label[i]=min(block)
            optimum=local(block)
            excess=max(excess,claim-optimum)
            total+=claim
        total+=sum(exit_price[i] for i in set(V)-assigned)
        assert total==value and min(exit_price)>=0
        for i,j in pairs:
            debit=sum(w for S,w in cuts if (i in S)!=(j in S))
            if label[i]==label[j]:assert debit==0
            else:excess=max(excess,exit_price[i]+exit_price[j]+debit-D[i][j])
        optimum=exact((1<<n)-1)
        if disable is None:assert excess<=0 and value<=optimum,(excess,value,optimum,D)
        stats[(d,"checked")]+=1
        return value,optimum,excess
    return verify


def line(xs):
    return distances([(x,) for x in xs])


if __name__=="__main__":
    assert __debug__
    for d in (2,3):
        # The two extra vertices at the right are very close. Ignoring
        # the last nearest-distance guard makes the value exceed optimum.
        counter=price_problem(line([6000,10500,0,-11300,-20900,-21100]),d)
        good,optimum,err=counter()
        bad,optimum,err=counter("h")
        assert good<=optimum<bad and err>0
        print("d",d,"outer without witness",bad,"proper",good,"optimum",optimum,"unit",ONE)
        counter=price_problem(line([6000,10500,0,-8500,-16500,110000]),d)
        counter()
        _,_,err=counter("transfer")
        assert err>0
        print("d",d,"inner without transfer loses",err,"unit",ONE)
        xx=[7500,12375,0,-9950,-14950,100000] if d==2 else [8000,13800,0,-9950,-14950,100000]
        example=price_problem(line(xx),d)
        example()
        example("guard")
        assert stats[d,"duplicate"]
        far=20500 if d==2 else 15200
        tag=price_problem(distances([(0,0),(0,3100),(0,3930),(-7800,0),(-8700,0),(far,0)]),d)
        good,optimum,err=tag()
        bad,optimum,err=tag("tag")
        assert bad>optimum and err>0
        print("d",d,"without tag",bad,"proper",good,"optimum",optimum,"unit",ONE)
        for q,w in ((-11300,-20900),(-8500,-12800),(-8500,-16500),(-6670,-12200)):
            for n in (6,8,10,12):
                for _ in range(50):
                    signs=[6000,10500,0,q,w,110000]
                    if n>=8:signs.extend([111000,111500])
                    if n>=10:signs.extend([130000,130100])
                    if n>=12:signs.extend([170000,173400])
                    coords=[(s+RNG.randrange(-65,66),)+tuple(RNG.randrange(-240,241) for _ in range(d-1))
                            for s in signs]
                    D=distances(coords)
                    if len({D[i][j] for i,j in combinations(range(n),2)})!=n*(n-1)//2:continue
                    price_problem(D,d)()
        for _ in range(120):
            profile=[6000,10500,0,-8500,-16500,106000,110500,100000,91500,83500]
            coords=[(s+RNG.randrange(-180,181),)+tuple(RNG.randrange(-260,261) for _ in range(d-1))
                    for s in profile]
            D=distances(coords)
            if len({D[i][j] for i,j in combinations(range(10),2)})!=45:continue
            price_problem(D,d)()
        for kind in ("outer","inner","larger","moved","formerly inactive","simultaneous"):
            assert stats[d,kind]>=20
    print("counts",sorted(stats.items()))
