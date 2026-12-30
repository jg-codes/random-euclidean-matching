#pragma once
#include "integer2.hpp"
const Ball a=ratio(17,20),B=ratio(1,2);
const Ball HALF=ratio(1,2),c=Ball(1)/(3*PI);
// Cosine rule, then the cosine of a maximal angle given lower
// bounds on the adjacent sides and an upper bound on the opposite.
inline Ball co(Ball s,Ball t,Ball r){
    return clamp((sq(s)+sq(t)-sq(r))/(2*s*t));
}
inline Ball bigco(Ball s,Ball t,Ball r){
    Ball p=max(s,t),q=min(s,t);
    Ball d=sq(p)-sq(r);
    if(sq(q).l>=d.h)return co(p,q,r);
    if(sq(q).h<=d.l)return clamp(root(d)/p);
    return co(p,root(max(sq(q),d)),r);
}
inline Ball width(Ball s,Ball t,Ball r){return ac(co(s,t,r));}
inline Ball angle(Ball s,Ball t,Ball r){return ac(bigco(s,t,r));}
// Normalized angle, planar circular segment and disk intersection.
inline Ball cap(Ball co){return min(1,max(0,ac(co)/PI));}
inline Ball cut(Ball co){return min(1,max(0,(ac(co)-co*root(1-sq(co)))/PI));}
inline Ball lens(Ball x,Ball y,Ball z){
    if(z.l>=x.h+y.h)return 0;
    Ball p=sq(x)-sq(y),q=sq(z);
    Ball w=clamp((q+p)/(2*x*z)),u=clamp((q-p)/(2*y*z));
    return sq(x)*cut(w)+sq(y)*cut(u);
}
// Exact angular complement of the union of two arcs.
inline Ball allowed(Ball cu,Ball cv,Ball theta) {
    Ball s=ac(cu), t=ac(cv);
    return pos(1-(s+t+min(s+t,max(theta,abs(s-t))))*rev);
}
inline Ball avoid(Ball cu,Ball cv,Ball theta) {
    return allowed(cu,cv,theta);
}
inline Ball polar(Ball fraction,int i,int count) {
    return cosine(PI*(1-fraction*(count-i)/count));
}
struct Shell {
    Ball t,T,h,cbeta;
};
// A knot in the witness volume, optionally repeated for distinct
// angular groups. All members except the risk carry real intervals.
struct Level {
    Ball y,W,E,theta;
    I risk;
};
struct Cell {
    int kind;
    bool far;
    Ball x,X,b,s,S,l,L,r,R,smalllo,smallrad,D;
    Ball u=1,Up=1;
    std::vector<Level> levels;
    Ball Hcore,H;
    std::vector<Ball> inc,available;
    // Witness for e in event 0 or q in event 2.
    Ball exterior(Ball k,Ball d,Ball y){
        Ball pair=kind==2?Ball(1):R;
        Ball other=far?smallrad:pair;
        Ball v=min(k,min(pos(d-pair),y));
        Ball e=angle(u,d,S),f=angle(d,other+y,R);
        Ball M=max(Up,pair);
        auto V=sq(k)/2-(e+f)*rev*(sq(k)-sq(v))+
                     c*(cube(v)/Up+(cube(k)-cube(v))/M);
        Ball J=lens(k,pair,pair+v);
        Ball cost=min(J,f*rev*(sq(k)-sq(v)));
        Ball both=lens(k,pair,d)+lens(k,other,other+y);
        return pos(max(V,sq(k)-lens(k,Up,Up)-min(both,J+cost)));
    }
    // Upper angle at a fixed lower side d when the other side is in [r,R].
    Ball restricted(Ball d,Ball other){
        Ball h=max(r,min(R,root(sq(d)-sq(other))));
        return co(d,h,other);
    }
    // Event 1. Orient q relative to the pair first, then the tag at v.
    template<class F>
    Ball first(F score_at,int nz,int ny){
        Ball frac=1-cap(clamp(r/(2*L)));
        Ball mass=0,c0=co(1,r,D);
        struct Near {
            Ball other,theta0,theta1,f,prev;
        };
        std::vector<Near> bins;
        for(int j=0;j<nz;++j){
            Ball cmax=polar(frac,j,nz);
            Ball cmin=polar(frac,j+1,nz);
            Ball z=max(r,min(R,l*cmax));
            Ball other=max(l,root(sq(l)+sq(z)-2*l*z*cmax));
            bins.push_back({other,ac(cmin),ac(restricted(other,L)),angle(l,other,R)*rev,0});
        }
        std::vector<Ball> ys;
        for(int i=0;i<=ny;++i)ys.push_back(b*i/ny);
        for(int i=1;i<=3;++i)ys.push_back(b+(1+a)*(l-b)*i/3);
        ys.push_back(a*(L-b));
        std::sort(ys.begin(),ys.end(),[](Ball x,Ball y){return x.l<y.l;});
        for(auto &y:ys)y=point(y.l);
        for(Ball y:ys){
            Ball k1=min(l,max(b,(a*b+y)/(1+a)));
            Ball K=max(l,min(2*l-R,7*l/5));
            Ball k2=min(K,b+y/a);
            bool more=(b+y/a).l>=L.h && K.h>k2.l;
            Ball e=angle(1+y,l,1),j=min(y,k1);
            auto rotation=[&](Ball k,Ball M){
                return sq(k)/2-e*rev*(sq(k)-sq(j))
                    +c*(cube(j)/L+(cube(k)-cube(j))/M);
            };
            // Inflate the forbidden ball at the origin separately on each shell.
            auto shell=[&](Ball k){
                Ball oc=lens(b,1,1+y),last=b;
                for(int i=1;i<=5;++i){
                    Ball h=b+(k-b)*i/5;
                    Ball m=1+a*(h-b);
                    oc=oc+lens(h,m,1+y)-lens(last,m,1+y);
                    last=h;
                }
                return sq(k)-lens(k,L,L)-oc;
            };
            Ball z1=sq(k1)-lens(k1,L,L)-lens(k1,1,1+y);
            Ball z2=shell(k2),z3=more?shell(K):Ball(0);
            Ball r1=rotation(k1,1),r2=rotation(k2,1+a*(k2-b));
            for(auto& row:bins){
                auto [other,t0,t1,f,prev]=row;
                auto loss=[&](Ball k){return min(lens(k,L,max(L,other)),f*sq(k));};
                Ball v=max(r1-f*sq(k1),r2-f*sq(k2));
                v=max(v,max(z1-loss(k1),z2-loss(k2)));
                if(more)v=max(v,z3-loss(K));
                Ball cur=score_at(pos(v));
                if(cur.l<=prev.l)continue;
                Ball measure=allowed(c0,co(1,l,1+y),t0)+allowed(c0,co(1,other,1+y),t1);
                mass=mass+(cur-prev)*measure;
                row.prev=cur;
            }
        }
        return mass*frac/nz;
    }
    static constexpr int ngroup=4,nw=9,n1=24;
    Ball search,select;
    std::vector<std::vector<Ball>> scores;
    void directions(){
        if(kind==1){
            for(int i=0;i<=n1;++i)levels.push_back({0,point(ratio(i*i,n1*n1).l),0,0,0});
            return;
        }
        search=kind==2?b+(u-1)/a:b;
        Ball Rv=kind==2?Ball(1):R;
        Ball f=min(min(co(s,u,Rv),co(S,u,Rv)),min(co(s,Up,Rv),co(S,Up,Rv)));
        // Minimum of cosine as a function of either side can be interior.
        // In event 0 s>=1, in event 2 u>=1, the other adjacent side is 1.
        select=1-cap(f);
        Ball maxW=sq(search)*(HALF+c*search);
        int groups=kind==0?ngroup:1;
        for(int i=0;i<groups;++i){
            Ball e=ac(polar(select,i,groups));
            for(int j=0;j<=nw;++j)levels.push_back({0,point((maxW*j/nw).l),0,e,0});
        }
    }
    // The pre-Jensen integral is increasing and concave in witness volume.
    Ball interpolate(Ball w,int block){
        int count=kind==1?n1:nw;
        auto& chord=scores[block];
        Ball t=point(pos(w).l);
        int i=0,base=block*(count+1);
        while(i<count && levels[base+i+1].W.l<=t.l)++i;
        if(i==count)return chord.back();
        Ball a=levels[base+i].W,b=levels[base+i+1].W;
        return point((chord[i]+(chord[i+1]-chord[i])*((t-a)/(b-a))).l);
    }
    // Events 0 and 2. First vary e or q in direction. Then vary w around v.
    Ball side(int nz,int ny){
        Ball ca=kind==0?clamp(r/(2*S)):co(1,r,D);
        Ball radius=kind==2?Ball(1):smallrad;
        Ball Rv=kind==2?Ball(1):R;
        Ball sum=0;
        for(int i=0;i<nz;++i){
            int block=kind==0?i*ngroup/nz:0;
            Ball cmax=polar(select,i,nz);
            Ball d=max(Rv,root(sq(pos(max(s-Up,u-S)))+2*s*u*(1-cmax)));
            Ball theta=angle(s,d,Up);
            if(d.l>=s.h)theta=width(d,max(s,min(S,root(sq(d)-sq(Up)))),Up);
            Ball prev=0;
            for(int j=0;j<=ny;++j){
                Ball y=search*j/ny;
                Ball cur=interpolate(exterior(search,d,y),block);
                if(cur.l<=prev.l)continue;
                Ball other=radius+y;
                Ball cb=restricted(d,other);
                Ball E=allowed(ca,cb,theta);
                sum=sum+(cur-prev)*E;
                prev=cur;
            }
        }
        return sum*select/nz;
    }
    // Near event 0 uses cumulative volumes of the void and tested shell.
    // In all other cases pay only for the actual void here.
    void core(int n){
        if(!kind && !far){
            std::vector<Ball> heights;
            Ball prev=0;
            for(int i=0;i<=n;++i){
                Ball k=b+(S-b)*i/n,t=1+a*(k-b),P=max(R,k);
                Ball delta=min(sq(t)-1,2*(sq(S)-sq(P))*cap(bigco(s,max(r,P),t)));
                heights.push_back(1+2*sq(P)-lens(1,P,S)-lens(P,P,R)+delta);
                if(i==n)break;
                Ball tlo=1+pos(a*(k-(1-x/a))),plo=max(r,k);
                Ball alpha=angle(tlo,plo,S);
                Ball beta=ac(1-sq(min(1,R/k))/2);
                Ball w=sq(k)*pos(HALF-(alpha+beta)*rev+c*k/max(t,P));
                prev=max(prev,w);
                available.push_back(prev);
            }
            for(int i=n-1;i>=0;--i)heights[i]=min(heights[i],heights[i+1]);
            for(int i=0;i<n;++i)inc.push_back(heights[i+1]-heights[i]);
            Hcore=heights[0];
            H=(3*Hcore+heights[n])/4;
        }else if(!kind){
            H=Hcore=1+sq(R)+sq(smallrad)-lens(1,R,S)-lens(R,smallrad,R);
        }else{
            H=Hcore=sq(Up)+2*sq(L)-lens(Up,L,S)-lens(L,L,R);
        }
    }
    // Outside candidates. Sort directions by distance to the closer
    // pair center and overfill earlier bins first.
    void competitors(const std::vector<Shell> &shells,int k){
        Ball q=far?smalllo:l,Q=far?R:L;
        std::vector<Ball> mass(levels.size());
        for(auto [t,T,h,cbeta]:shells){
            if(T.h<=u.l)continue;
            Ball vol=pos(sq(T)-sq(max(t,u)));
            Ball psi;
            if(kind)psi=min(cbeta,co(1,T,l));
            else{
                Ball f=far?max(max(co(s,t,r),co(s,T,r)),max(co(S,t,r),co(S,T,r))):T/(2*s);
                psi=clamp(min(f,max(co(s,t,h),co(S,t,h))));
            }
            Ball gap=(1-cap(psi))/k;
            Ball area=1-cap(psi);
            for(int j=0;j<int(levels.size());++j){
                if(!kind && j%(nw+1)==0)area=avoid(cbeta,psi,levels[j].theta);
                mass[j]=area;
            }
            Ball h2=sq(h);
            Ball M=max(T,Q);
            Ball base=h2*(HALF+c*h/T);
            Ball a0=max(h,q);
            Ball V=0;
            // Additional lower distance from the union of two rotating caps.
            Ball avoid0=max(max(co(s,t,a0),co(S,t,a0)),max(co(s,T,a0),co(S,T,a0)));
            Ball alpha0=cap(avoid0)-width(s,s,R)*rev;
            for(int i=0;i<k;++i){
                Ball fstar=max(alpha0+gap*i,(cap(avoid0)+gap*i)/2);
                Ball cosf=cosine(PI*fstar),pp=max(t,s),qq=max(min(t,s),pp*cosf);
                Ball d2=sq(a0);
                if(fstar.l>0)d2=max(d2,sq(pp-qq)+2*pp*qq*(1-cosf));
                Ball d=root(d2);
                if(d.l>=Q.h+h.h)V=max(V,base);
                else{
                    Ball f=width(d,d,R),e=angle(t,d,S);
                    Ball cover=min(h,pos(d-Q)),loss=pos(h2-sq(cover));
                    Ball J=lens(h,Q,max(Q,d));
                    Ball v1=base-J-min(J,loss*f*rev);
                    Ball dmax=max(d,Q);
                    Ball excess=pos((sq(dmax)-sq(Q))/(2*h*dmax)-h*pos(1/M-1/dmax)/2);
                    Ball v2=base-loss*pos(e+f-excess)*rev
                              -c*(cube(h)-cube(cover))*(1/T-1/M);
                    V=max(V,max(v1,v2));
                }
                // Bound the decreasing inverse-power difference at the
                // lower endpoint. All angular groups have identical knots.
                I z=H.l+V.l;
                I top=powhi(z);
                I offset=gap.l*i;
                int count=kind==1?n1+1:nw+1;
                I diff[n1+1];
                for(int j=0;j<count;++j) {
                    diff[j]=top-powlo(z+levels[j].W.h);
                    assert(diff[j]>=0);
                }
                for(int j=0;j<int(levels.size());j+=count){
                    I take=std::min(gap.h,mass[j].h-offset);
                    if(take<=0)continue;
                    I product=mulhi(vol.h,take);
                    for(int i=0;i<count;++i)
                        levels[j+i].risk=fit(Wide(levels[j+i].risk)+mulhi(product,diff[i]));
                }
            }
        }
    }
    Ball value(const std::vector<Shell> &shells,int k,int ny,int nz,int nn){
        if(kind==2){u=l;Up=L;l=L=1;}
        directions();
        core(nn);
        competitors(shells,k);
        int j=0;
        for(auto [y,W,E,theta,uprisk]:levels){
            Ball risk=point(uprisk)+(Hcore-H)*diff92(H,W);
            for(int i=0;i<int(inc.size());++i)
                risk=risk+inc[i]*diff92(H+available[i],W);
            Ball z=score(diff72(H,W),risk);
            if(j%(kind==1?n1+1:nw+1)==0)scores.emplace_back();
            auto& block=scores.back();
            block.push_back(block.empty()?z:max(z,block.back()));
            ++j;
        }
        if(kind==1)return first([&](Ball w){return interpolate(w,0);},nz,ny);
        return side(nz,ny);
    }
};
