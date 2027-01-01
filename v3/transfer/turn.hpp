// On a fixed radial box, integrate over angle(zq,qw) once. A direction
// between zq and zw suffices for both anchor tests. Interpolate the
// resulting concave bound as a function of the clearance angle of zq.
#include <array>
#include <cmath>

constexpr i64 N=1024, C=1LL<<24, K=16;
static_assert(N%(2*K)==0);
i64 cosine[N+1],cdf[2*N+1],index_of_sine[8193];
static i64 isqrt64(i64 n){
    assert(n>=0);
    i64 r=i64(sqrt(double(n)));
    while(r*r>n)--r;
    while((r+1)*(r+1)<=n)++r;
    return r;
}
static void setup(){
    for(i64& val:cosine){
        long long v;
        assert(scanf("%lld",&v)==1 && -C<=v && v<=C);
        val=v;
    }
    assert(cosine[0]==C && cosine[N/2]==0 && cosine[N]==-C);
    for(i64 k=1;k<=N;k++)assert(cosine[k-1]>cosine[k]);
    for(i64 k=-N/2;k<=N/2;k++){
        if(d==2)cdf[N+k]=C/2+C*k/N;
        else if(k<0)cdf[N+k]=C/2-up(-11*k*C,7*N);
        else cdf[N+k]=C/2+cosine[N/2-k]/2;
    }
    i64 k=0;
    for(i64 x=0;x<=8192;x++){
        while(k<N/2 && (cosine[N/2-k-1]+1)*8192<=x*C)++k;
        index_of_sine[x]=k;
    }
}
// Floor acos(t)/pi to a grid using only lower bounds on cosine.
static i64 arc_lower(i64 p,i64 q){
    assert(0<=p && p<=q);
    i64 l=0,h=N/2+1;
    while(l+1<h){
        i64 k=(l+h)/2;
        if(cosine[k]*q>=C*p)l=k;else h=k;
    }
    return l;
}
// Upper grid angle. The supplied cosine is a lower bound.
static i64 arc_upper(i64 p,i64 q){
    assert(0<=p && p<=q);
    i64 l=0,h=N/2;
    while(l+1<h){
        i64 k=(l+h)/2;
        if((cosine[k]+1)*q<=C*p)h=k;else l=k;
    }
    return h;
}
struct Turn{
    i64 mass=0;
    array<i64,K+1> val{};
    void build(i64 R,i64 Rp,i64 S,i64 Sp,i64 M100){
        assert(M100>0 && R>=Sp);
        for(i64 i=1;i<=N;i++){
            // Lower bound for |zw|, expressed in units of 1/H.
            i64 cos=cosine[i];
            i64 b=(R-Sp)*(R-Sp)*C+2*R*S*(C+cos);
            b=max(b,(R*R+S*S)*C+2*R*(cos<0?Sp:S)*cos);
            i64 L=isqrt64(b/C);
            if(L<Rp || 100*L<M100)continue;
            // Poses with cos(i*pi/N) <= dot <= cos((i-1)*pi/N).
            i64 dm=d==2?C/N:(cosine[i-1]-cosine[i]-1)/2;
            i64 y=arc_lower(M100,100*L);
            i64 phi=arc_upper(R*R+L*L-Sp*Sp,2*Rp*L);
            mass+=dm;
            for(i64 k=0;k<=K;k++){
                i64 x=k*(N/(2*K));
                i64 j=min({2*x,2*y,x+y-phi});
                val[k]+=dm*cdf[N+(j-(j<0))/2];
            }
        }
        assert(0<=mass && mass<=C);
    }
    i64 get(i64 x,i64 penalty) const{
        const i64 step=N/(2*K);
        i64 k=min(K-1,x/step),l=x-k*step;
        i64 hi=((step-l)*val[k]+l*val[k+1])/step;
        return max<i64>(0,hi-mass*penalty)/(C*C/F);
    }
};
// Upper bound for the mean normalized angle at z, given |yz|>|xz|.
// Use v=P/H and the tangent bound arg(1+v exp(i b)) <= v b/(1+v).
static i64 penalty(i64 P){
    if(d==2)return up(C*P*(3*H+P),24*H*(H+P));
    i128 num=50*(8*i128(H)*H-i128(P)*P)*3+157*i128(P)*(3*H+P)*2;
    return up(C*P*num,24*157*i128(H)*(H+P)*(2*H+P));
}
// The smallest cosine threshold from the permitted radius interval.
static i64 clearance(i64 u,i64 A,i64 P,i64 R,i64 Rp,i64 J){
    i64 b=max<i64>(0,R*R-J*J),l=A+A*P/H;
    i64 x;
    if(u*u<=b && b<=l*l)x=isqrt64(b*(1LL<<26))/Rp;
    else {
        i64 t=b<u*u?u:l;
        x=8192*(t*t+b)/(2*t*Rp);
    }
    assert(x>=0);
    return index_of_sine[min<i64>(x,8192)];
}
