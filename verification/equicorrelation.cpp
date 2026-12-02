// C++17. Compile without -ffast-math, with -ffp-contract=off. Requires MPFR.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <mpfr.h>
using std::min; using std::max;
struct I {
    double l,h;
    I(double a=0):l(a),h(a){}
    I(double a,double b):l(a),h(b){if(!(a<=b))throw std::runtime_error("interval");}
};
double dn(double x){return std::nextafter(x,-INFINITY);}
double up(double x){return std::nextafter(x, INFINITY);}
I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a){return {-a.h,-a.l};}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){std::array<double,4> v={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};return {dn(*std::min_element(v.begin(),v.end())),up(*std::max_element(v.begin(),v.end()))};}
I operator/(I a,I b){if(b.l<=0&&b.h>=0)throw std::runtime_error("division through zero");return a*I(dn(1/b.h),up(1/b.l));}
I sq(I a){double v=a.l*a.l,w=a.h*a.h;return {a.l<=0&&a.h>=0?0:dn(min(v,w)),up(max(v,w))};}
I rt(I a){if(a.l<0)throw std::runtime_error("sqrt");return {dn(std::sqrt(a.l)),up(std::sqrt(a.h))};}
I mpfun(double x,int kind){
    mpfr_t t,lo,hi;mpfr_inits2(80,t,lo,hi,(mpfr_ptr)0);
    mpfr_set_d(t,x,MPFR_RNDN);
    if(kind==0){mpfr_exp(lo,t,MPFR_RNDD);mpfr_exp(hi,t,MPFR_RNDU);}
    else {mpfr_erf(lo,t,MPFR_RNDD);mpfr_erf(hi,t,MPFR_RNDU);}
    I a(mpfr_get_d(lo,MPFR_RNDD),mpfr_get_d(hi,MPFR_RNDU));
    mpfr_clears(t,lo,hi,(mpfr_ptr)0);return a;
}
struct Table {
    int kind;
    static constexpr int n=16384;
    std::map<int,I> cache;
    I grid(int k){
        auto it=cache.find(k);
        if(it!=cache.end())return it->second;
        return cache.emplace(k,mpfun(double(k)/n,kind)).first->second;
    }
    I eval(I a){return {grid(static_cast<int>(std::floor(n*a.l))).l,grid(static_cast<int>(std::ceil(n*a.h))).h};}
};
Table ex{0},er{1};
I expi(I a){return ex.eval(a);}
I erfi(I a){return er.eval(a);}
const I sqrt2=rt(2);
// Enclose the standard normal density prefactor using the MPFR bounds for pi.
I normal_density_constant(){
    mpfr_t lo,hi;mpfr_inits2(80,lo,hi,(mpfr_ptr)0);
    mpfr_const_pi(lo,MPFR_RNDD);mpfr_const_pi(hi,MPFR_RNDU);
    I pi(mpfr_get_d(lo,MPFR_RNDD),mpfr_get_d(hi,MPFR_RNDU));
    mpfr_clears(lo,hi,(mpfr_ptr)0);return I(1)/rt(I(2)*pi);
}
const I invsqrttwopi=normal_density_constant();
I quantile(double alpha,int rank){
    // t = rank*alpha/3. Compare erf(x/sqrt(2)) with 1-t.
    I target=I(1)-I(alpha)*I(rank)/I(3);
    double lo=0,hi=8;
    for(int k=0;k<44;k++){
        double mid=(lo+hi)/2;
        I v=I(mid)/sqrt2;
        I w(mpfun(v.l,1).l,mpfun(v.h,1).h);
        if(w.h<target.l)lo=mid;
        else if(w.l>target.h)hi=mid;
        else break;
    }
    return {lo,hi};
}
std::map<std::pair<double,int>,I> qcache;
I cut(double a,int k){auto key=std::make_pair(a,k);auto it=qcache.find(key);if(it!=qcache.end())return it->second;return qcache.emplace(key,quantile(a,k)).first->second;}
I cut(I a,int k){return {cut(a.h,k).l,cut(a.l,k).h};}
struct D{I v,d;D(double s=0):v(s),d(0){} D(I s):v(s),d(0){} D(I s,I t):v(s),d(t){}};
D operator+(D a,D b){return {a.v+b.v,a.d+b.d};}
D operator-(D a){return {-a.v,-a.d};}
D operator-(D a,D b){return a+(-b);}
D operator*(D a,D b){return {a.v*b.v,a.d*b.v+a.v*b.d};}
D operator/(D a,D b){D c;c.v=a.v/b.v;c.d=(a.d-c.v*b.d)/b.v;return c;}
D dsq(D a){return {sq(a.v),I(2)*a.v*a.d};}
D drt(D a){I t=rt(a.v);return {t,a.d/(I(2)*t)};}
D dexp(D a){I t=expi(a.v);return {t,t*a.d};}
D cdf(D a){return {(I(1)+erfi(a.v/sqrt2))/I(2),invsqrttwopi*expi(-sq(a.v)/I(2))*a.d};}
D absbelow(D z,D mu,D sd){if(z.v.h==0)return D(0);return cdf((z-mu)/sd)+cdf((z+mu)/sd)-1;}
D evaluate(I a,I rr){
    D c(cut(a,3)), b(cut(a,2)), A(cut(a,1)),r(rr,I(1));
    D var=(1-r)*(1+2*r)/(1+r),sd=drt(var),beta=r/(1+r),den=2*(1-dsq(r));
    D ans;
    auto term=[&](D x,D y,D lo,D hi,int weight){
        D g[2];
        for(int k=0;k<2;k++){
            int s=k==0?1:-1;
            D mu=beta*(x+s*y);
            D density=dexp(-(dsq(x)+dsq(y)-2*s*r*x*y)/den);
            g[k]=density*(absbelow(hi,mu,sd)-absbelow(lo,mu,sd));
        }
        ans=ans+weight*(g[0]-g[1]);
    };
    term(c,c,c,A,1);term(c,b,b,A,-2);term(c,A,c,b,-2);
    term(b,b,0,c,1);term(b,A,0,c,-2);
    return ans;
}
int derivative_proof(double lo, double hi){
    if(!std::numeric_limits<double>::is_iec559||std::numeric_limits<double>::radix!=2)throw std::runtime_error("requires IEEE-754");

    // bisections and endpoints in these ranges are exactly representable dyadics.
    struct Box{I a,r;};std::vector<Box> q={{I(lo,hi),I(-.375,-.0625)},{I(lo,hi),I(-.0625,0)}};
    unsigned long proved=0,visits=0;double lower=INFINITY,upper=-INFINITY;
    while(!q.empty()){
        auto [a,r]=q.back();q.pop_back();++visits;
        D z=evaluate(a,r);
        if(r.h<=-.0625 && z.v.l>0){++proved;lower=min(lower,z.v.l);continue;}
        if(r.l>=-.0625 && z.d.h<0){++proved;upper=max(upper,z.d.h);continue;}
        if(visits%500000==0)std::fprintf(stderr,"%lu %zu %.9g %.9g\n",visits,q.size(),a.l,r.l);
        if(min(a.h-a.l,r.h-r.l)<1e-9){std::fprintf(stderr,"failed [%.13g,%.13g] [%.13g,%.13g] %.15g %.15g\n",a.l,a.h,r.l,r.h,z.v.l,z.d.h);return 1;}
        if((a.h-a.l)*(.30+2.6*std::abs(a.l-.52))>=r.h-r.l){
            double m=(a.l+a.h)/2;q.push_back({I(a.l,m),r});q.push_back({I(m,a.h),r});
        }else{
            double m=(r.l+r.h)/2;q.push_back({a,I(r.l,m)});q.push_back({a,I(m,r.h)});
        }
    }
    std::printf("alpha [%.10g, %.10g], correlation [-3/8,0]\nverified %lu leaves after %lu visits; min positive lower bound %.8g; max negative derivative upper bound %.8g\n",lo,hi,proved,visits,lower,upper);
    return 0;
}

I normal_mass(I lo,I hi,I mu,I sigma){
    if(sigma.l<=0) return {0,1};
    auto below=[&](I z){if(z.h==0)return I(0);return (erfi((z-mu)/(sigma*sqrt2))+erfi((z+mu)/(sigma*sqrt2)))/I(2);};
    I mass=below(hi)-below(lo);return {max(0.,mass.l),min(1.,mass.h)};
}
I derivative_kernel(I a,I r){
    I c=cut(a,3),b=cut(a,2),A=cut(a,1);
    I vv=(1-r)*(1+2*r)/(1+r);
    I sigma=rt(I(max(0.,vv.l),vv.h)),beta=r/(1+r),den=2*(1-sq(r));
    I ans;
    auto term=[&](I x,I y,I lo,I hi,int weight){
        I g[2];
        for(int k=0;k<2;k++){
            int s=k==0?1:-1;
            I mu=beta*(x+s*y);
            I density=expi(-(sq(x)+sq(y)-2*s*r*x*y)/den);
            g[k]=density*normal_mass(lo,hi,mu,sigma);
        }
        ans=ans+I(weight)*(g[0]-g[1]);
    };
    term(c,c,c,A,1);term(c,b,b,A,-2);term(c,A,c,b,-2);
    term(b,b,0,c,1);term(b,A,0,c,-2);
    return ans/rt(1-sq(r));
}
bool integrate_band(I a, int depth,double& certified){
    const int grid=1<<depth;
    I gap;
    for(int j=grid/8;j<grid/2;++j){
        double right=-double(j)/grid,left=-double(j+1)/grid;
        I rate=derivative_kernel(a,I(left,right));
        I increment=rate*I(1./grid);
        if(right<=-.375&& (gap+I(min(0.,increment.l))).l<=0)return false;
        gap=gap+increment;
    }
    certified=gap.l;return true;
}
int global_band(double lo,double hi){
    std::vector<I> q={I(lo,hi)};unsigned long n=0,nc=0;double worst=INFINITY;
    while(!q.empty()){
        I a=q.back();q.pop_back();++n;
        int depth= a.h-a.l>.025?6:(a.h-a.l>.008?8:10);
        double gap=0;
        if(integrate_band(a,depth,gap)){++nc;worst=min(worst,gap);continue;}
        if(a.h-a.l<0.001) {
            if(integrate_band(a,13,gap)){++nc;worst=min(worst,gap);continue;}
        }
        if(a.h-a.l<.00003)throw std::runtime_error("integration failed");
        double m=(a.l+a.h)/2;q.emplace_back(a.l,m);q.emplace_back(m,a.h);
    }
    std::printf("extension r=[-1/2,-3/8], %lu level intervals (%lu visits), smallest terminal scaled gap %.8g\n",nc,n,worst);return 0;
}
int upper_endpoint(){
    // Check both ordered two-variable thresholds on each dyadic h-cell.
    double worst=1;
    I q=I(2)/I(5), sigma=rt(I(1)-sq(q));
    for(int j=0;j<64;++j){
        I h(double(j)/2048,double(j+1)/2048);
        I original(1-h.h,1-h.l);
        I effective(1-7*h.h/4,1-7*h.l/4);
        for(int k=1;k<=2;++k){
            I diff=cut(original,k)-sigma*cut(effective,k)-q*cut(original,3);
            if(diff.l<=0)throw std::runtime_error("upper-endpoint inequality");
            worst=min(worst,diff.l);
        }
    }
    std::printf("upper endpoint: 128 scalar cells; smallest lower threshold gap %.10g\n",worst);
    return 0;
}
int main(int argc,char**argv){
    if(!std::numeric_limits<double>::is_iec559 || std::numeric_limits<double>::radix!=2)
        throw std::runtime_error("requires IEEE-754 binary64");
    const double lo=1./1024,hi=31./32;
    if(argc==2 && std::string(argv[1])=="endpoint")return upper_endpoint();
    if(argc==2 && std::string(argv[1])=="extension")return global_band(lo,hi);
    if(argc==2 && std::string(argv[1])=="derivative")return derivative_proof(lo,hi);
    if(argc!=1)throw std::runtime_error("optional mode: derivative, extension, endpoint");
    if(derivative_proof(lo,hi)!=0)return 1;
    if(global_band(lo,hi)!=0)return 1;
    return upper_endpoint();
}
