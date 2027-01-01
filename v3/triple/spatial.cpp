// Spatial odd triples in random minimum matching, in units of length per terminal.
// Based on Gast v2, cover/bound.cpp. Restricted gamma intervals and the
// spherical-lens estimate are explained in the new proof. Anonymous in
// teorth/optimizationproblems#1800 suggested the stationary cosine test.
// Compile with a C++20 compiler and assertions enabled.
#include "directed.hpp"
#include <iomanip>
#include <array>
namespace {
constexpr int d=3;
Ball power(Ball z){return cube(z);}
Ball low(Ball x){return point(x.l);}
Ball high(Ball x){return point(x.h);}
const Ball a=ratio(3,4),c=ratio(33,50);
const Ball half=ratio(1,2),pref=ratio(62035049,100000000);
constexpr int NA=32,NB=16,AZ=NA*8,BZ=NB*3,NZ=96;
I cost[AZ+1][BZ+1];

// LUT for the angular component of one blocker.
void build_cost(){
    for(int i=0;i<=AZ;i++)for(int j=0;j<=BZ;j++){
        Ball sum=0;
        for(int p=0;p<NZ;p++){
            Ball z=ratio(p,NZ),w=ratio(p+1,NZ);
            Ball v=1-sq(z);
            Ball x=min(1,z*(ratio(i,NA)+z*ratio(j,NB))/root(v*(1+z)));
            if constexpr(d==3)sum=sum+root((1+w)*4/(3+w))*v*root(v)*sq(1-x)*(1-x/3);
            else sum=sum+v*sq(1-min(1,3*z*(ratio(i,NA)+z*ratio(j,NB))/(PI*root(v*(1+z)))));
        }
        cost[i][j]=(d==3?(sum/NZ/(4*PI)).h:(sum/NZ/18).h);
    }
}
// P active radius, R other radius, L distance between centers, k lower
// companion radius and u an upper bound to k/P. Each Ball may enclose a cell.
Ball loss(Ball P,Ball R,Ball L,Ball k,Ball u){
    Ball delta=sq(P)-sq(R),B=sq(L),T=2*P*L;
    Ball angle=(delta+B)/T,A=low(angle);
    Ball tau=low((sq(P)+sq(R)-B)/T);
    Ball nu=low(k/(2*L));
    Ball s=high(root(pos(1-sq(min(1,pos(A))))));
    int i=0,j=0;
    Ball extra=0;
    if(tau.l<0){
        Ball z=min(1,(-tau)/nu);
        Ball integral=(-tau)*(sq(z)/2-fourth(z)/4)-nu*cube(z)*(ratio(1,3)-sq(z)/5);
        if constexpr(d==3)extra=integral*3/8;
        else {
            // Cauchy bound is always available, tangent bound when the cosine is separated from 1.
            extra=root(2*u*z*integral)/3;
            Ball s0=low(root(pos(1-sq(min(1,pos(high(angle)))))));
            if(s0.l>=U/2048) {
                Ball v=sq(z);
                Ball integral2=(-tau)*v*(half-v/8-sq(v)/48)
                     -nu*cube(z)*(ratio(1,3)-v/10-sq(v)/56);
                extra=min(extra,2*u*integral2/(3*PI*s0));
            }
        }
    }else if(s.h>0){
        i=int(std::min<Wide>(AZ,Wide(tau.l)*NA/s.h));
        j=int(std::min<Wide>(BZ,Wide(nu.l)*NB/s.h));
    }
    if constexpr(d==3)return high(u*(s*point(cost[i][j])+extra));
    else return high(u*point(cost[i][j])+extra);
}

Ball lens(Ball x,Ball z,Ball L){
    if(L.l>=x.h+z.h)return 0;
    auto cap=[](Ball u){
        if constexpr(d==3)return sq(1-u)*(2+u)/4;
        else return (ac(u)-u*root(pos(1-sq(u))))/PI;
    };
    Ball diff=sq(x)-sq(z);
    return power(x)*cap(clamp((sq(L)+diff)/(2*L*x)))
          +power(z)*cap(clamp((sq(L)-diff)/(2*L*z)));
}
Ball upper_ac(Ball v){return high(ac(low(v)));}
Ball lower_ac(Ball v){return low(ac(high(v)));}
// Lower bound on four times the conditional-angle numerator from TRIANGLE.md.
Ball angular(Ball A,Ball C,Ball D){
    Ball base=pos(A-D)*(1-C);
    if(C.h>=U || D.l<=-U || D.h>=U)return base;
    Ball q=A*D,r2=(1-sq(A))*(1-sq(D)),s=C-q;
    if(sq(s).h>=r2.l)return base;
    Ball r=root(r2);
    if((r*(1-C)).l<U/16384 || (r*(1+C)).l<U/16384)return base;
    Ball g=root(r2-sq(s));
    Ball theta=ac(s/r);
    Ball phi=upper_ac(((1-q)*s-r2)/(r*(1-C)));
    Ball chi=lower_ac(((1+q)*s+r2)/(r*(1+C)));
    return base+pos((2*g-2*(C+q)*theta-(1-C)*abs(A-D)*phi+(1+C)*abs(A+D)*chi)*rev);
}
Ball mean_union(Ball X,Ball Z,Ball rl,Ball rh,int q){
    Ball yy=lens(X,X,rh),zz=lens(X,Z,1);
    Ball H=2*power(X)+power(Z)-yy-zz;
    for(int i=0;i<q;i++){
        Ball r=X+rh*(i+1)/q,vol=power(r)-power(X+rh*i/q);
        Ball y=lens(X,r,rh),z=lens(Z,r,1);
        assert(vol.l>0);
        Ball M;
        if constexpr(d==3){
            Ball C=high(max(0,clamp(1-2*(y-yy)/vol)));
            Ball D=high(clamp(1-2*(z-zz)/vol));
            M=angular(rl/2,C,D)/(2+rh);
        }else {
            Ball p=low(max(0,min(half,(y-yy)/vol))),v=low(max(0,min(1,(z-zz)/vol)));
            Ball theta=high(ac(rl/2)/PI);
            M=pos(sq(pos(p+v-theta))-sq(pos(abs(p-v)-theta)))/(4*(1-ac(rh/2)/PI));
        }
        Ball weight=power(X+rl*(i+1)/q)-power(X+rl*i/q);
        H=H-weight*M;
        yy=y;zz=z;
    }
    return high(H);
}
struct Radius {
    Ball m,b,C,B,start;
    Radius(Ball m_,Ball b_,Ball aa):m(m_),b(b_){
        C=max(1,2*m);
        B=max(C,min(m/(1-c),b/(1-a)));
        start=max(max(m,1-m)/c,max(aa,(1-b)/a));
    }
    Ball val(Ball k)const{return min(B,max(C,min(m+c*k,b+a*k)));}
    // Upper unconditioned growing volume, and upper ratio k/P on the slab.
    std::pair<Ball,Ball> mass(Ball k,Ball K)const{
        Ball l=max(k,low(start)),u=min(K,high(B));
        if(l.l>=u.h)return {0,0};
        Ball v=val(u);
        Ball slope=((b+a*l).l>=(m+c*l).h)?c:a;
        Ball step=high((u-l)*slope);
        return {high(power(high(v))-power(pos(high(v)-step))),high(min(1,u/low(v)))};
    }
};
struct Slab {Ball V,w,penalty,deficit,mx,mz,sx,sz;};
Ball surface(Ball P){
    if constexpr(d==2)return P;
    else return sq(P);
}

// Gamma(2,1) restricted to disjoint intervals in x=h*lambda.
// All dyadics use the enclosing arithmetic of Gast's v2 cover/directed.hpp.
static_assert(BITS==44 && d==3);
struct Stratum {I l,r,den,mean,pref;}; // floor dyadics, r=-1 is infinity
const Stratum cuts[]={ {0,10995116277760,451361501704,6933346887252,1617361659285},{10995116277760,21990232555520,1862579797984,16544203895750,3856623600687},{21990232555520,87960930222080,13085343227168,43314027038766,14035146389473},{87960930222080,-1,2192901517558,108485147273898,1297860392081} };
constexpr int numcuts=int(sizeof(cuts)/sizeof(cuts[0]));
constexpr int PHI_BITS=14;
constexpr I STEP_PHI=U>>PHI_BITS, SIZE=I(40)<<PHI_BITS;
constexpr I ROUND_PHI=U>>(2*PHI_BITS+3);
std::vector<Ball> phi_table;

static void build_phi(){
    assert(phi_table.empty() && ROUND_PHI==8192);
    phi_table.reserve(SIZE+1);
    // exp(-40)*(1+40+40^2/2)<1/U, checked in intervals.py.
    for(I i=0;i<=SIZE;i++){
        Ball x=point(i*STEP_PHI), z=x/64;
        Ball p=1;
        for(int j=14;j>=1;j--) p=1-z*p/j;
        // Alternating error at most (5/8)^15/15! < 1/U.
        p=p+Ball(-1,1);
        for(int j=0;j<6;j++)p=sq(p);
        phi_table.push_back(max(0,min(1,p*(1+x+sq(x)/2))));
    }
    assert(phi_table.front().h==U && phi_table.back().l==0);
}
static I phi_endpoint(I x,bool upper){
    assert(x>=0);
    if(x>=40*U)return upper?1:0;
    I i=x/STEP_PHI,r=x%STEP_PHI;
    auto read=[&](I j){return upper?phi_table[j].h:phi_table[j].l;};
    Wide y=Wide(STEP_PHI-r)*read(i)+Wide(r)*read(i+1);
    return upper?std::min(U,fit((y+STEP_PHI-1)/STEP_PHI)+ROUND_PHI)
                :std::max(I(0),fit(y/STEP_PHI)-ROUND_PHI);
}
static Ball phi(Ball x){return Ball(phi_endpoint(x.h,false),phi_endpoint(x.l,true));}
static Ball enclosure(I lo){return Ball(lo,lo+1);}
static Ball factor(Ball h,Ball w,int j){
    assert(h.l>0 && w.l>=0 && j>=0 && j<numcuts);
    if(w.h==0)return 1;
    auto [l,r,den,mean,pref]=cuts[j];
    Ball z=1+w/h;
    Ball p=l==0?Ball(1):phi(point(l)*z);
    Ball q=r<0?Ball(0):phi(point(r)*z);
    return min(1,max(0,(p-q)*cube(h/(h+w))/enclosure(den)));
}
static Ball score(Ball h,Ball F,int j){
    Ball arg=enclosure(cuts[j].mean)*(1-F/h);
    assert(arg.l<10*U);
    return low(point(cuts[j].pref)*point(exp_lower(arg.l)));
}
static Ball common(Ball h){
    double guess=std::cbrt(double(U)/h.l);
    assert(std::isfinite(guess) && guess>0 && guess<=2);
    I r=I(guess*U);
    while((cube(point(r))*h).h>U)--r;
    assert(r>=0 && (cube(point(r))*h).h<=U);
    return low(point(r)/h/h);
}

// Common cone bound. For fixed L>0, D in [l,h], radius <= slope*D+w.
static Ball line(Ball L,Ball slope,Ball w,Ball l,Ball h){
    Ball P=sq(L)-sq(w),Q=1-sq(slope);
    Ball D=max(l,min(h,root(pos(P)/Q)));
    return (P/D+Q*D-2*slope*w)/(2*L);
}
static Ball newcone(Ball L,Ball l,Ball h,const Radius &X){
    // If C still dominates at h for the whole rectangle, the radius is constant.
    // Once the c-line wins over the a-line, it keeps winning as D increases.
    Ball slope=min(X.m+c*h,X.b+a*h).h<=X.C.l ? Ball(0)
               :(X.b+a*l).l>=(X.m+c*l).h ? c:a;
    Ball start=max(l,high(X.val(l)));
    return line(L,slope,high(start-slope*l),l,h);
}
static Ball entry(Ball rl,Ball rh,Ball l,const Radius &X){
    Ball slope=ratio(1,4);
    Ball M=max((1-c)*l,((1-a)*l+a*rh)/2);
    Ball w=high(1+pos(high(X.m)-M)-slope*rh);
    return line(1,slope,w,rl,rh);
}
static Ball lenscost(Ball D,const Radius &X){
    Ball k=high(min(D,max(0,max((D-X.m)/c,(D-X.b)/a))));
    return high(cube(k)*(half+3*k/(16*D)));
}

// A lower estimate for the mean contribution saved in the exponent.
// Inserted in the anonymous namespace of the checked spatial sweep.
struct Free {Ball volume, cost;};
static Ball joint(Ball a0,Ball u0,Ball v0){
    // Four times the unconditional mass. The three angle tests can
    // be permuted. Keep the two elementary bounds near tangencies.
    std::array<I,3> ends={clamp(a0).l,clamp(u0).l,clamp(v0).l};
    std::sort(ends.begin(),ends.end());
    if(ends[0]<=-U)return 0;
    Ball A=point(ends[0]),C=point(-ends[1]),D=point(-ends[2]);
    Ball elementary=(1+A)*pos(-C-D);
    Ball cropped=(1-D)*(1+A)-(1+C)*min(1-D,1+A);
    return low(max(elementary,max(cropped,angular(A,C,D))));
}
static std::vector<Free> relief(Ball rl,Ball rh,const Radius &X,const Radius &Z,int bins){
    assert(d==3 && rl.l>0);
    std::vector<Free> out;
    Ball core=low(X.C),finish=low(X.B);
    if(finish.l<=U)return out;
    // The true core can run into a shell bin. Its exponent saving is
    // then one, which dominates every positive shell factor we use.
    auto sample=[&](Ball l,Ball h,bool interior){
        if(h.l<=l.l)return;
        Ball M=max((1-c)*l,((1-a)*l+a*rl)/2);
        Ball req=high(1+pos(high(X.m)-M));
        if(req.l>=U+rh.h)return;
        Ball A=(sq(rl)+1-sq(req))/(2*rl);
        Ball ey=pos(high(X.val(l))-l),ez=pos(high(Z.val(l))-l);
        // d -> X(d)-d and Z(d)-d both decrease.
        Ball u=rl/(2*h)-ey*(2*l+ey)/(2*l*rl);
        Ball v=1/(2*h)-ez*(2*l+ez)/(2*l);
        Ball e=max(A,entry(rl,rh,l,X));
        Ball ang=joint(e,max(u,newcone(rl,l,h,X)),max(v,newcone(1,l,h,Z)));
        ang=max(ang,joint(A,u,v));
        if(ang.l<=0)return;
        Ball weight=low((cube(h)-cube(l))*ang/(2+rh));
        if(weight.l<=0)return;
        Ball k=high(min(h,max(0,max((h-X.m)/c,(h-X.b)/a))));
        Ball cost=min(high(11*cube(k)/16),high((lenscost(l,X)+lenscost(h,X))/2));
        out.push_back({weight,interior?Ball(0):cost});
    };
    auto split=[&](Ball lo,Ball hi,int count,bool inner){
        if(hi.l<=lo.l)return;
        for(int i=0;i<count;++i)
            sample(low(lo+(hi-lo)*i/count),low(lo+(hi-lo)*(i+1)/count),inner);
    };
    split(1,core,std::max(1,bins/4),true);
    split(core,finish,bins,false);
    return out;
}
Ball cell(Ball rl,Ball rh,Ball tl,Ball th,int m,int q,const std::vector<Ball>& dists){
    Ball R(rl.l,rh.h),T(tl.l,th.h);
    Ball slack=max(1-c-R/2,(1-a)*(1-R)/2);
    Ball tx=pos(T-slack),my=min(c,(1+a*(1-R))/2)+T;
    Radius X(R/2+tx,(1-a)*R+2*tx,R);
    Radius Z(my,2*my-a,1);
    Ball k0=low(max(rl,half/c)),km=high(Z.B);
    assert(km.l>=k0.h && X.B.h<=km.h);
    k0=max(k0,min(km,low(X.B.h<=X.C.l?Z.start:min(X.start,Z.start))));
    std::vector<Slab> data(m+1);
    for(int i=0;i<=m;i++){
        Ball k=low(k0+(km-k0)*i/m);
        Ball x=X.val(k),z=Z.val(k);
        data[i].V=mean_union(high(x),high(z),rl,rh,q);
        if(i==m)break;
        Ball K=low(k0+(km-k0)*(i+1)/m);
        Ball x1=X.val(K),z1=Z.val(K);
        Ball p(x.l,x1.h),v(z.l,z1.h);
        auto [dx,ux]=X.mass(k,K);
        auto [dz,uz]=Z.mass(k,K);
        Ball lo=low(x),up=low(z);
        Ball g1=1-sq(rh/lo)/2;
        Ball f=max(lo,root(sq(up)-1));
        Ball g2=(sq(up)+sq(f)-1)/(2*up*f);
        Ball c1=upper_ac(g1)*rev,c2=upper_ac(g2)*rev;
        Ball chi=low(min(root(2),k/high(x)));
        Ball zeta=high(min(1,K/low(z1)));
        Ball J=min(c2,pos(chi-zeta)*rev/2);
        Ball penalty=high(c1+c2-d*J/(d+1));
        if constexpr(d==3)penalty=high(penalty-3*sq(chi)*(c1+c2-J)/40);
        Ball D=low(half+(d==3?(k/high(z))*3/16:(k/high(z))/(3*PI)));
        assert(D.l>penalty.h && penalty.l>0);
        Ball deficit=0;
        auto pair=[&](Ball L){
            Ball e=0;
            if(dx.h>0)e=e+dx*loss(p,v,L,k,ux);
            if(dz.h>0)e=e+dz*loss(v,p,L,k,uz);
            return e;
        };
        if(dx.h>0)deficit=2*dx*loss(p,p,R,k,ux);
        if(dx.h>0 || dz.h>0){
            deficit=deficit+pair(1);
            Ball temp=0;
            for(Ball L:dists)temp=temp+pair(L);
            deficit=deficit+temp/int(dists.size());
        }
        data[i].w=low(power(k)*D);
        data[i].penalty=penalty;
        data[i].deficit=high(deficit);
        // Upper density of exposed points per unit normalized slab length.
        // The two equal balls lose at least their common cap.
        Ball mx=0,mz=0,sx=0,sz=0;
        if(dx.h>0 || dz.h>0){
            assert(K.l>k.h);
            if(dx.h>0){
                Ball u=rh/(2*lo);
                Ball E=(d==3?(1+u)/2:1-ac(u)/PI);
                mx=high(2*d*a*(K-k)*surface(high(x1))*E);
                sx=low(pos((low(X.start)-k)/(K-k)));
            }
            if(dz.h>0){
                mz=high(d*a*(K-k)*surface(high(z1)));
                sz=low(pos((low(Z.start)-k)/(K-k)));
            }
        }
        data[i].mx=mx; data[i].mz=mz; data[i].sx=sx; data[i].sz=sz;
    }
    for(int i=m;i>0;i--)data[i-1].V=min(data[i-1].V,data[i].V);
    Ball V0=data[0].V;
    Ball h0=low(V0*(2*d)/(2*d+1)),h1=V0;
    for(int i=0;i<m;i++){
        Ball v=h0/(h0+data[i].w);
        h1=h1+(data[i+1].V-data[i].V)*cube(v)*(3*v-2);
    }
    Ball hb=low(max(h0*7/10,h1*(2*d)/(2*d+1)));
    const auto items=relief(rl,rh,X,Z,196);
    Ball total=0;
    Ball h=hb;
    Ball scale=common(h);
    for(int part=0;part<numcuts;part++){
        Ball Fs=V0,Fb=V0,Fr=V0,cur=0,large=0,running=0;
        for(int i=m-1;i>=0;i--){
            auto [V,w,penalty,deficit,mx,mz,sx,sz]=data[i];
            Ball k=low(k0+(km-k0)*i/m);
            Ball base=factor(h,w,part);
            Ball lower=low(w-power(k)*penalty);
            Ball top=factor(h,lower,part);
            large=max(large,high(top));
            cur=max(cur,high(base));
            Ball diff=data[i+1].V-V,extra=deficit*(top-base)/penalty;
            Fs=Fs+cur*diff+extra;
            Fb=Fb+large*diff;
            // Discount the base factor linearly, paying for the early part
            // above the new constant by the upper density in that portion.
            Ball K=low(k0+(km-k0)*(i+1)/m);
            Ball slope=low(pos(base-factor(h,w+3*lower*(K-k)/k,part)));
            assert(slope.l>=0 && slope.h<=base.l);
            Ball u=0;
            if((mx+mz).l>=U/32768){
                u=low(min(1,(min(diff,mx+mz)+mx*sx+mz*sz)/(mx+mz)));
                if(mx.l>=U/32768)u=min(u,low(min(1,min(diff,mx)/mx+sx)));
                if(mz.l>=U/32768)u=min(u,low(min(1,min(diff,mz)/mz+sz)));
            }
            Ball over=slope*(mx*sq(pos(u-sx))+mz*sq(pos(u-sz)))/2;
            running=max(running,high(base-slope*u));
            Fr=Fr+running*diff+extra+over;
        }
        Ball F0=min(Fr,min(Fs,Fb));
        Ball sub=0;
        for(const Free &item:items)sub=sub+item.volume*factor(h,item.cost,part);
        sub=low(sub);
        assert(sub.l>=0 && F0.l>sub.h);
        total=total+score(h,F0-sub,part);
    }
    return low(total*scale);
}
}
int main(int argc,char** argv){
    assert(argc==5);
    int n=std::stoi(argv[1]),m=std::stoi(argv[2]),q=std::stoi(argv[3]),b=std::stoi(argv[4]);
    assert(n>=8 && n<=400 && m>=1 && m<=400 && q>=1 && q<=16 && b>=1 && b<=64);
    assert(d==3?(cube(pref)*(4*PI)/3).h<U:(sq(pref)*PI).h<U);
    prepare_cos(); build_cost(); build_phi();
    std::vector<Ball> S,T;
    for(int i=0;i<=3*n;i++){
        Ball u=ratio(i,3*n);
        S.push_back(low(u*(7-3*u)/4));
    }
    auto block=[&](Ball l,Ball u,int count){
        for(int j=0;j<count;j++)T.push_back(low(l+(u-l)*j/count));
    };
    block(0,ratio(1,10),n);
    block(ratio(1,10),ratio(3,10),n);
    block(ratio(3,10),ratio(3,4),n*2/3);
    block(ratio(3,4),ratio(3,2),n/3);
    block(ratio(3,2),3,n/5); T.push_back(3);
    Ball rad=0;
    long long cells=0;
    for(size_t i=1;i+1<S.size();i++){
        Ball rl=S[i],rh=S[i+1];
        Ball W;
        if constexpr(d==3)W=pref*((cube(rh)-cube(rl))/2+3*(fourth(rh)-fourth(rl))/16);
        else W=pref*(sq(rh)-sq(rl))*(1-ac(rl/2)/PI);
        std::vector<Ball> dists;
        for(int j=0;j<b;j++){
            if constexpr(d==3){
                Ball L=root(1+(2*rl+sq(rl))*j/b);
                Ball H=root(1+(2*rh+sq(rh))*(j+1)/b);
                dists.emplace_back(L.l,H.h);
            }else{
                Ball R(rl.l,rh.h);
                Ball angle((ac(-rl/2)*j/b).l,(ac(-rh/2)*(j+1)/b).h);
                dists.push_back(root(max(1,1+sq(R)+2*R*cosine(angle))));
            }
        }
        for(size_t j=0;j+1<T.size();j++){
            Ball radial=cell(rl,rh,T[j],T[j+1],m,q,dists);
            Ball wr=W*(T[j+1]-T[j]);
            rad=rad+wr*radial;
            cells++;
        }
    }
    auto floor=[](Ball val){return I(Wide(val.l)*100000000000000000LL/U);};
    std::cout << "{\"dimension\":"<<d<<",\"n\":"<<n<<",\"m\":"<<m<<",\"q\":"<<q<<",\"b\":"<<b<<",\"cells\":"<<cells
             <<",\"denominator\":100000000000000000"
             <<",\"floor\":"<<floor(rad)<<"}\n";
    return 0;
}
