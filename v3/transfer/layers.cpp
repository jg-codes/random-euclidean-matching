#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

// Integer rectangle bounds for the two disjoint extra triple layers.
// In geometry use lengths in units of 1/H, volumes in units of 1/D.
// All products involving 128-bit factors remain below 2^127 for n<=198.
using namespace std;
using i64 = int64_t;
using i128 = __int128_t;
constexpr i64 D=1024, U=1LL<<36, F=1LL<<17;
constexpr int MAXVOL=64*D;
i64 n,d,a,c,H,unit;
vector<i64> table;
static i64 up(i128 p,i128 q){
    assert(p>=0 && q>0);
    return i64((p+q-1)/q);
}
static i128 pw(i64 x,int j){
    i128 y=1;
    for(int k=0;k<j;k++)y*=x;
    return y;
}
static string fmt(i128 x){
    if(x<10)return string(1,char('0'+x));
    return fmt(x/10)+char('0'+x%10);
}
// Ball volume, then additional volume as a smaller ball moves a distance t.
// j_2 is rounded up to 100/157 and j_3 is exactly 3/4.
static i64 ball(i64 X){
    return up(D*pw(X,d),pw(H,d));
}
static i64 ext(i64 Z,i64 X,i64 t){
    assert(0<=X && X<=Z && Z<=2*H && 0<=t && t<=4*H);
    i64 h=Z-X;
    if(t<=h || X==0)return 0;
    if(t>=Z+X)return ball(X);
    i128 B=24*i128(X)*X*t-(d-1)*(i128(t)*(t-h)*(t-h)+3*i128(h)*(Z+X-t)*(Z+X-t));
    assert(B>=0);
    if(d==2) return up(D*100*i128(t-h)*B,157*24*i128(X)*t*pw(H,2));
    return up(D*3*i128(t-h)*B,4*24*i128(t)*pw(H,3));
}
// Adding the larger ball second. Reverse the order when needed.
static i64 extra(i64 Z,i64 X,i64 t){
    if(Z>=X)return ext(Z,X,t);
    return up(D*(pw(X,d)-pw(Z,d)),pw(H,d))+ext(X,Z,t);
}
#include "turn.hpp"
vector<Turn> sectors;
vector<char> built;
struct Row{
    i64 R,Rp,S,Sp,id,vol;
    i64 weight;
};
static i64 weight(i64 j,i64 k,int e,int f,i64 den1,i64 den2){
    return i64(U*(pw(j+1,e)-pw(j,e))*(pw(k+1,f)-pw(k,f))/(pw(den1,e)*pw(den2,f)));
}
static vector<Row> make_rows(i64 u,i64 A,i64 B,bool inner){
    vector<Row> out;
    // The true u is at most A. The lower endpoint B bounds the
    // guaranteed outer range, while Z bounds the enlarged void.
    i64 Z=min(up(50*H,100-c),up(100*H-a*u,100-a));
    for(i64 j=inner?1:2*n;j<(inner?2*n:4*n);++j){
        i64 R=j*unit,Rp=R+unit;
        if(inner && (2*R<H || R<A))continue;
        if(!inner && Rp>B)continue;
        for(i64 l=1;l<j;++l){
            i64 S=l*unit,Sp=S+unit;
            bool tag=inner && 2*c*R>=100*H;
            if(inner && !tag && S<H-R)continue;
            if(!inner && (c*S<100*Rp-50*H || a*(S-A)<100*(Rp-H)))continue;
            i64 W=tag?Rp:H;
            i64 M100=max(100*W,50*(H+Sp));
            i64 id=4*n*j+l;
            if(!built[id]){
                sectors[id].build(R,Rp,S,Sp,M100);
                built[id]=1;
            }
            i64 Q=inner?Rp:Sp;
            i64 T=2*(Sp-R+H/2);
            if(inner)T=Sp<=2*R-H?W:max(W,up(50*T,100-c));
            assert(Q<=Z && T>0 && T<=2*H);
            i64 vol=ext(Z,Q,Rp)+min(extra(Q,T,Sp),extra(Z,T,Rp+Sp));
            out.push_back({R,Rp,S,Sp,id,vol,weight(j,l,d,d,2*n,2*n)});
        }
    }
    return out;
}
static i128 compute(bool inner){
    i128 total=0;
    i64 cells=0,used=0;
    for(i64 j=1;j<n;++j){
        i64 u=j*2*unit,A=u+2*unit;
        i64 B=min(50*H/(100-c),(100*H-a*A)/(100-a));
        i64 Z=min(up(50*H,100-c),up(100*H-a*u,100-a));
        auto rows=make_rows(u,A,B,inner);
        for(i64 i=0;i<n;++i){
            i64 p=i*2*unit,P=p+2*unit;
            i64 twice_Y=A*min(2*c*H,(100+a)*H-a*p);
            if(!inner && twice_Y>100*H*H)continue;
            bool need_mate=A*min(2*c*H,200*H-100*p)>100*H*H;
            i64 xy=A*P/H;
            assert(A*P==xy*H && u*P%H==0);
            i64 val=max(xy,H-2*u+2*u*P/H);
            i64 intercept=max((100-a)*xy,100*H-200*u+(200-a)*u*P/H);
            i64 X=max(A,min(up(50*val,100-c),up(intercept,100-a)));
            X=min(X,Z);
            i64 wr=weight(i,j,d,2*d,n,n);
            i64 cost_angle=penalty(P);
            i64 tri=(d==2?F/2+F*7*p/(44*H):F/2+F*p/(4*H));
            auto first_three=[&](i64 radius){
                return ball(Z)+extra(Z,radius,A)+
                    min(ext(radius,radius,xy),extra(Z,radius,A+xy));
            };
            const i64 base=first_three(X);
            const i64 raised=inner?first_three(max(X,up(50*val,100-c))):base;
            for(auto r:rows){
                if(inner && need_mate && 2*r.Rp-r.S>H)continue;
                bool reset=inner && r.R*H<A*(2*H-p);
                ++cells;
                i64 off=r.Rp;
                if(inner){
                    i64 low=2*c*r.R>=100*H?r.R:H;
                    off=min({off,(H+r.Sp)/2,H/2+r.Sp-(100-c)*low/100});
                }
                i64 J=max({A,r.Sp,off-u*(H-P)/H});
                if(!inner && d==2) J=max(J,2*r.Rp-H-a*(r.S-xy)/100);
                i64 x=clearance(u,A,P,r.R,r.Rp,J);
                i64 g=tri*sectors[r.id].get(x,cost_angle)/F;
                assert(g>=0 && g<=F);
                i64 cost=(reset?raised:base)+r.vol;
                assert(D<=cost && cost<=MAXVOL);
                if(!g || !wr || !r.weight || !table[cost])continue;
                ++used;
                total+=i128(g)*wr*r.weight*table[cost];
            }
        }
    }
    printf("%s %lld %lld %s\n",inner?"inner":"outer",(long long)cells,(long long)used,fmt(total).c_str());
    return total;
}
int main(int argc,char**argv){
    assert(argc==3);
    d=atoi(argv[1]);n=atoi(argv[2]);
    assert((d==2||d==3) && 4<=n && n<=198);
    a=d==2?85:75; c=d==2?75:66;
    H=4*n*n; unit=2*n;
    table.assign(MAXVOL+1,0);
    for(auto& x:table){
        long long val;
        assert(scanf("%lld",&val)==1 && val>=0 && val<=(1LL<<28));
        x=val;
    }
    setup();
    sectors.resize(16*n*n);
    built.resize(16*n*n);
    i128 out=compute(false),in=compute(true);
    printf("combined %s\n",fmt(out+in).c_str());
}
