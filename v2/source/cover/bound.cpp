// Odd triple integral by mean exterior losses, both dimensions. See COVER.md.
// Set -DDIM=2 or -DDIM=3. Use C++20 with assertions enabled.
#include "directed.hpp"
#include <iomanip>
#include <array>
#ifndef DIM
#define DIM 3
#endif
namespace {
constexpr int d=DIM;
static_assert(d==2 || d==3);
Ball power(Ball z){if constexpr(d==2)return sq(z);else return cube(z);}
Ball low(Ball x){return point(x.l);}
Ball high(Ball x){return point(x.h);}
const Ball a=(d==2?ratio(17,20):ratio(3,4)),c=(d==2?ratio(3,4):ratio(33,50));
const Ball half=ratio(1,2),psi=ratio(422784,1000000);
const Ball pref=(d==2?ratio(56418958,100000000):ratio(62035049,100000000));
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
struct Result{Ball plain,sharp,radial;};
Ball surface(Ball P){
    if constexpr(d==2)return P;
    else return sq(P);
}
Ball evaluate(Ball h,Ball F){
    I r;
    if constexpr(d==3){
        double guess=std::cbrt(double(U)/h.l);
        assert(std::isfinite(guess) && guess>0 && guess<=2);
        r=I(guess*U);
        while((cube(point(r))*h).h>U)--r;
        assert((cube(point(r))*h).h<=U);
    }else r=low(root(1/h)).l;
    Ball arg=psi/d+2*(1-F/h);
    assert(arg.l<2*U);
    return low(point(exp_lower(arg.l))*point(r)/sq(h));
}
Result cell(Ball rl,Ball rh,Ball tl,Ball th,int m,int q,const std::vector<Ball>& dists){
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
    Ball h=low(max(h0*7/10,h1*(2*d)/(2*d+1)));
    Ball Fs=V0,Fb=V0,Fr=V0,cur=0,large=0,running=0;
    for(int i=m-1;i>=0;i--){
        auto [V,w,penalty,deficit,mx,mz,sx,sz]=data[i];
        Ball k=low(k0+(km-k0)*i/m);
        Ball base=cube(h/(h+w));
        Ball lower=low(w-power(k)*penalty);
        Ball top=cube(h/(h+lower));
        large=max(large,high(top));
        cur=max(cur,high(base));
        Ball diff=data[i+1].V-V,extra=deficit*(top-base)/penalty;
        Fs=Fs+cur*diff+extra;
        Fb=Fb+large*diff;
        // Discount the base factor linearly, paying for the early part
        // above the new constant by the upper density in that portion.
        Ball K=low(k0+(km-k0)*(i+1)/m);
        Ball slope=low(base*3*d*(K-k)*lower/(k*(h+lower*(1+3*(power(K)-power(k))/power(k)))));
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
    return {evaluate(h,Fb),evaluate(h,min(Fs,Fb)),evaluate(h,min(Fr,min(Fs,Fb)))};
}
}
int main(int argc,char** argv){
    assert(argc==5);
    int n=std::stoi(argv[1]),m=std::stoi(argv[2]),q=std::stoi(argv[3]),b=std::stoi(argv[4]);
    assert(n>=8 && n<=400 && m>=1 && m<=400 && q>=1 && q<=16 && b>=1 && b<=64);
    assert(d==3?(cube(pref)*(4*PI)/3).h<U:(sq(pref)*PI).h<U);
    prepare_cos(); build_cost();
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
    Ball base=0,total=0,rad=0;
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
            auto [plain,sharp,radial]=cell(rl,rh,T[j],T[j+1],m,q,dists);
            Ball wr=W*(T[j+1]-T[j]);
            base=base+wr*plain; total=total+wr*sharp; rad=rad+wr*radial;
            cells++;
        }
    }
    auto floor=[](Ball val){return I(Wide(val.l)*100000000000000000LL/U);};
    std::cout << "{\"dimension\":"<<d<<",\"n\":"<<n<<",\"m\":"<<m<<",\"q\":"<<q<<",\"b\":"<<b<<",\"cells\":"<<cells
             <<",\"denominator\":100000000000000000,\"rotation_only\":"<<floor(base)
             <<",\"mean_loss\":"<<floor(total)<<",\"floor\":"<<floor(rad)<<"}\n";
    return 0;
}
