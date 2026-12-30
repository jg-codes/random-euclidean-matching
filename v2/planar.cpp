// Extra planar vertex contribution for a=17/20, c=3/4.
// Compile with g++ -O3 -std=c++20 planar.cpp -o planar
// The formulas, parameter order and arithmetic proof are in PLANAR.md.
#include "geometry2.hpp"
const I digits=100000000000000000LL;
struct Config {
    int n,p,m,k,ny,nz,g,j,nn;
};
static Wide calculate(int kind,Config cfg) {
    auto [n,p,m,k,ny,nz,ng,nj,nn]=cfg;
    int count=kind?nj:ng;
    Wide total=0;
    for(int i=0;i<n;++i){
        Ball x=B*i/n,X=B*(i+1)/n,b=1-X/a;
        Ball weightx=(cube(X)-cube(x))/(3*a*count);
        std::vector<Shell> shells;
        Ball t=1;
        for(int j=1;j<=m;++j){
            Ball T=1+X*ratio(j*(j+m),2*m*m)/(1-a);
            Ball h=b+(t-1)/a;
            shells.push_back({t,T,h,co(1,t,h)});
            t=T;
        }
        auto knot=[&](int j){
            return j<=p?(1-a)*j/p:1-a+a*ratio((j-p)*(j+p),8*p*p);
        };
        for(int j=0;j<3*p;++j){
            Ball z=knot(j),Z=knot(j+1),mid=(z+Z)/2;
            Ball jac;
            if(kind)jac=(Z-z)*min(1-a,mid)/a;
            else jac=(Z-z)*min(1-mid,1-a+(2*a-1)*mid/(1-a))/(1-a);
            if(kind==2)jac=jac*a;
            // Lower and upper bounds on both endpoints of the r interval.
            Ball s=1,S=1,l,L,D=1,rl,ru,tl,tu;
            if(kind){
                l=1-X*(1-z)/a;L=1-x*(1-Z)/a;
                rl=b;ru=1-x/a;
                tl=min(1-X,l);tu=min(1-x,L);
                if(kind==2){l=1+x*(1-Z);L=1+X*(1-z);}
            }else{
                l=s=1+x*z/(1-a);L=S=1+X*Z/(1-a);
                auto ends=[&](Ball x,Ball z){
                    Ball y=x*z/(1-a);
                    return std::pair<Ball,Ball>(1+(y-x)/a,1+min(y,2*y-x));
                };
                rl=min(ends(x,z).first,ends(X,z).first);
                ru=max(ends(x,Z).first,ends(X,Z).first);
                tl=min(ends(x,z).second,ends(X,z).second);
                tu=max(ends(x,Z).second,ends(X,Z).second);
            }
            for(int g=0;g<count;++g){
                Ball r=rl+(tl-rl)*g/count,hi=rl+(tl-rl)*(g+1)/count;
                Ball R=ru+(tu-ru)*(g+1)/count;
                Ball smalllo=r,smallrad=R;
                bool far=!kind && j>=p;
                // In far event 0, the void around w may be smaller.
                if(far){
                    auto aux=[&](Ball z,int w){return 1-2*(1-ratio(w,count))*(1-z)/a;};
                    Ball d=aux(z,g),e=aux(Z,g+1);
                    smalllo=1+min(x*d,X*d);
                    smallrad=min(R,1+max(x*e,X*e));
                }
                // In events 1 and 2, the tag's price test toward w is
                // raised too. The full range |w|>=1 suffices.
                Cell cell{kind,far,x,X,b,s,S,l,L,r,R,smalllo,smallrad,D};
                Ball area=cell.value(shells,k,ny,nz,nn);
                Ball weight=15*weightx*jac*l*(r+hi)/2;
                // Keep both dyadic scales until the entire sum is complete.
                total+=Wide(std::max(I(0),area.l))*std::max(I(0),weight.l);
                assert(total>=0 && total<Wide(U)*U);
            }
        }
    }
    return total;
}
// Decimal floor by repeated long division, no floating point conversion.
I decimal(Wide x){
    I q=0;
    for(I i=1;i<digits;i*=10){
        x*=10;
        q=q*10+I(x>>(2*BITS));
        x%=Wide(U)*U;
    }
    return q;
}
int main(int argc,char **argv){
    assert(argc==10 || argc==11);
    std::vector<int> args;
    for(int i=1;i<=9;++i){
        int n=std::stoi(argv[i]);
        assert(n>0 && n<=1024);args.push_back(n);
    }
    int start=argc>10?std::stoi(argv[10]):0;
    int end=argc>10?start+1:3;
    assert(0<=start && end<=3);
    Config cfg{args[0],args[1],args[2],args[3],args[4],args[5],args[6],args[7],args[8]};
    prepare_cos();prepare_powers();
    for(int kind=start;kind<end;++kind) {
        auto time=std::clock();
        auto value=decimal(calculate(kind,cfg));
        std::cout<<"kind "<<kind<<" lower "<<value<<" / "<<digits<<" cpu "<<(std::clock()-time)/double(CLOCKS_PER_SEC)<<std::endl;
    }
}
