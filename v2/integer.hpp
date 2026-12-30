#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <string>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error "Verification assertions must remain enabled"
#endif
// All real intervals use inclusive endpoints at the dyadic scale U.
// Check the range before narrowing products or quotients.
using I = std::int64_t;
using Wide = __int128;
constexpr int BITS=44;
constexpr I U=I(1)<<BITS;
constexpr I LIMIT=I(1)<<61;
inline I fit(Wide v) {
    assert(v>=-LIMIT && v<=LIMIT);
    return I(v);
}
inline I mullo(I x,I y) { return fit((Wide(x)*y)>>BITS); }
inline I mulhi(I x,I y) { return -mullo(-x,y); }
inline I divlo(I x,I y) {
    assert(y>0);
    return x>=0?fit(Wide(x)*U/y):-fit((Wide(-x)*U+y-1)/y);
}
inline I divhi(I x,I y) { return -divlo(-x,y); }
struct Ball {
    I l,h;
    Ball(I v=0):l(fit(Wide(v)*U)),h(l){}
    Ball(I l,I h):l(l),h(h) { assert(-LIMIT<=l && l<=h && h<=LIMIT); }
};
inline Ball point(I x){return Ball(x,x);}
inline Ball ratio(I n,I d){
    assert(n>=0 && d>0);
    return Ball(fit(Wide(n)*U/d),fit((Wide(n)*U+d-1)/d));
}
inline Ball operator-(Ball x){ return Ball(-x.h,-x.l); }
inline Ball operator+(Ball x,Ball y){return Ball(x.l+y.l,x.h+y.h);}
inline Ball operator-(Ball x,Ball y){return x+(-y);}
inline Ball operator*(Ball x,Ball y){
    if(x.l>=0 && y.l>=0)return Ball(mullo(x.l,y.l),mulhi(x.h,y.h));
    if(x.h<=0 && y.h<=0)return Ball(mullo(x.h,y.h),mulhi(x.l,y.l));
    if(x.l>=0 && y.h<=0)return Ball(mullo(x.h,y.l),mulhi(x.l,y.h));
    if(x.h<=0 && y.l>=0)return Ball(mullo(x.l,y.h),mulhi(x.h,y.l));
    auto l=std::min({mullo(x.l,y.l),mullo(x.l,y.h),mullo(x.h,y.l),mullo(x.h,y.h)});
    auto h=std::max({mulhi(x.l,y.l),mulhi(x.l,y.h),mulhi(x.h,y.l),mulhi(x.h,y.h)});
    return Ball(l,h);
}
inline Ball operator/(Ball x,Ball y){
    assert(y.l>0);
    return Ball(divlo(x.l,x.l>=0?y.h:y.l),divhi(x.h,x.h>=0?y.l:y.h));
}
inline Ball operator/(Ball x,int d){
    assert(d>0);
    return Ball(x.l>=0?x.l/d:-((-x.l+d-1)/d),x.h>=0?(x.h+d-1)/d:-((-x.h)/d));
}
inline Ball operator*(Ball x,int d){if(d<0)return (-x)*(-d);return Ball(fit(Wide(x.l)*d),fit(Wide(x.h)*d));}
inline Ball operator*(int d,Ball x){return x*d;}
inline Ball min(Ball x,Ball y){return Ball(std::min(x.l,y.l),std::min(x.h,y.h));}
inline Ball max(Ball x,Ball y){return Ball(std::max(x.l,y.l),std::max(x.h,y.h));}
inline Ball abs(Ball x){return max(x,-x);}
inline Ball pos(Ball x){return max(x,0);}
inline Ball clamp(Ball x){return max(-1,min(1,x));}
inline Ball sq(Ball x){return x*x;}
inline Ball cube(Ball x){return sq(x)*x;}
inline Ball fourth(Ball x){return sq(sq(x));}
inline I isqrt(I v) {
    assert(v>=0);
    Wide t=Wide(v)*U;
    double y0=std::sqrt(static_cast<double>(t));
    assert(std::isfinite(y0) && y0>=0 && y0<=LIMIT);
    I y=fit(I(y0));
    while (Wide(y)*y>t)--y;
    while (Wide(y+1)*(y+1)<=t)++y;
    assert(y>=0 && Wide(y)*y<=t && Wide(y+1)*(y+1)>t);
    return y;
}
inline Ball root(Ball a){
    auto b=pos(a);
    return Ball(isqrt(b.l),isqrt(b.h)+1);
}
const Ball PI(ratio(3141592653589793LL,1000000000000000LL).l,
              ratio(3141592653589794LL,1000000000000000LL).h);
const Ball rev=Ball(1)/(2*PI);
// Verify all angle brackets via a table of cosine enclosures on [0,pi].
constexpr int NANG=1<<16;
constexpr I STEP=U/NANG;
std::vector<Ball> cosines;
inline void prepare_cos() {
    for(I i=0;i*STEP<=PI.l;++i){
        auto x2=sq(point(i*STEP));
        Ball v=1;
        for(int j=16;j>0;--j) v=1-x2*v/(2*j*(2*j-1));
        cosines.push_back(v+Ball(-1,1));
    }
}
inline I guess_angle(Ball c) {
    double x=std::acos(double(c.l+c.h)/(2.*U))*NANG;
    assert(std::isfinite(x) && x>=0 && x<4*NANG);
    return std::min(I(x),I(cosines.size())-1);
}
inline Ball ac(Ball c) {
    c=clamp(c);
    I i=guess_angle(c),j=i+1;
    while(i>0 && cosines[i].l<c.h)--i;
    while(j<I(cosines.size()) && cosines[j].h>c.l)++j;
    return Ball(i*STEP,j<I(cosines.size())?j*STEP:PI.h);
}
inline Ball cosine(Ball a) {
    a=max(0,min(a,PI));
    I i=a.l/STEP,j=(a.h+STEP-1)/STEP;
    return clamp(Ball(j<I(cosines.size())?cosines[j].l:-U,cosines[i].h));
}
// Table for t^(-13/3). Bracket t^(-1/3) by checking the cubed product.
constexpr I INV=1<<12;
constexpr I WIDTH=U/INV;
constexpr I MAXARG=64;
std::vector<Ball> powers;
inline void prepare_powers(){
    powers.resize(MAXARG*INV+4);
    for(I i=INV/2;i<I(powers.size());++i){
        Ball t=point(i*WIDTH);
        double approx=U/std::cbrt(double(i)/INV);
        assert(std::isfinite(approx) && approx>=0 && approx<=2*U);
        I lo=I(approx),hi=lo+1;
        while((cube(point(lo))*t).h>U)--lo;
        while((cube(point(hi))*t).l<U)++hi;
        powers[i]=Ball(lo,hi)/sq(t)/sq(t);
    }
}
// Convexity. Use the chord on the current cell as an upper bound.
// Extend the two adjacent chords to get lower bounds.
inline I powhi(I t){
    assert(t>=U*3/4 && t<=MAXARG*U);
    I i=t/WIDTH,a=powers[i].h,b=powers[i+1].h;
    return a+mulhi((t-i*WIDTH)*INV,b-a);
}
inline I powlo(I t){
    assert(t>=U*3/4 && t<=MAXARG*U);
    I i=t/WIDTH,a=powers[i].l,b=powers[i+1].l;
    I w=(t-i*WIDTH)*INV;
    return std::max(a+mullo(w,a-powers[i-1].h),b+mullo(U-w,b-powers[i+2].h));
}
inline Ball pow43(Ball t){return Ball(powlo(t.h),powhi(t.l));}
inline Ball pow33(Ball t){return t*pow43(t);}
inline Ball diff43(Ball t,Ball w){return pow43(t)-pow43(t+w);}
inline Ball diff33(Ball t,Ball w){return pow33(t)-pow33(t+w);}
inline I exp_lower(I x) {
    constexpr I k=1<<18;
    I y=U+(x>=0?x/k:-((-x+k-1)/k));
    if(y<=0)return 0;
    for(int j=0;j<18;++j)y=mullo(y,y);
    return y;
}
// Lower bound for mean * exp(-(10/3)*risk/mean).
// Drop very small terms and clip large positive exponents to one.
inline Ball score(Ball mean,Ball risk) {
    if(mean.l<=0)return 0;
    Ball a=-10*risk/3;
    if(a.l<=-24*mean.l)return 0;
    if(a.l>=mean.h)return point(mullo(mean.l,exp_lower(U)));
    I q=(a/mean).l;
    return point(mullo(mean.l,exp_lower(q)));
}
