// Verify high-level monotonicity by differentiating the same five-term kernel.
#define main other_certificate_main
#include "equicorrelation.cpp"
#undef main

// Cross derivatives with respect to alpha and correlation.
struct J {
    I v, a, r, ar;
    J(double x=0):v(x),a(0),r(0),ar(0){}
    J(I value,I alpha,I rho,I cross):v(value),a(alpha),r(rho),ar(cross){}
};
J combine(J x, I f, I d, I dd){
    return {f, d*x.a, d*x.r, dd*x.a*x.r+d*x.ar};
}
J operator+(J x,J y){return {x.v+y.v,x.a+y.a,x.r+y.r,x.ar+y.ar};}
J operator-(J x){return {-x.v,-x.a,-x.r,-x.ar};}
J operator-(J x,J y){return x+(-y);}
J operator*(J x,J y){return {x.v*y.v,x.a*y.v+x.v*y.a,x.r*y.v+x.v*y.r,
 x.ar*y.v+x.a*y.r+x.r*y.a+x.v*y.ar};}
J operator/(J x,J y){I t=I(1)/y.v;return x*combine(y,t,-sq(t),I(2)*sq(t)*t);}
J jsq(J x){return combine(x,sq(x.v),I(2)*x.v,I(2));}
J jsqrt(J x){I f=rt(x.v);return combine(x,f,I(1)/(I(2)*f),-I(1)/(I(4)*f*x.v));}
J jexp(J x){I f=expi(x.v);return combine(x,f,f,f);}
J jcdf(J x){I f=(I(1)+erfi(x.v/sqrt2))/I(2);I phi=invsqrttwopi*expi(-sq(x.v)/I(2));
return combine(x,f,phi,-x.v*phi);}
J below(J z,J mu,J sd){
    if(z.v.h==0&&z.a.h==0&&z.a.l==0)return J(0);
    return jcdf((z-mu)/sd)+jcdf((z+mu)/sd)-J(1);
}
J quant(I a,int k){I v=cut(a,k);I phi=invsqrttwopi*expi(-sq(v)/I(2));
    return {v,-I(k)/(I(6)*phi),I(0),I(0)};}
J kernel2(I alpha,I rho){
    J c=quant(alpha,3),b=quant(alpha,2),a=quant(alpha,1),r(rho,I(0),I(1),I(0));
    J sd=jsqrt((1-r)*(1+2*r)/(1+r)), beta=r/(1+r),den=2*(1-jsq(r));
    J ans;
    auto term=[&](J x,J y,J lo,J hi,int weight){
        J v[2];
        for(int i=0;i<2;i++){
            int s=i==0?1:-1;J mu=beta*(x+s*y);
            J f=jexp(-(jsq(x)+jsq(y)-2*s*r*x*y)/den);
            v[i]=f*(below(hi,mu,sd)-below(lo,mu,sd));
        }
        ans=ans+weight*(v[0]-v[1]);
    };
    term(c,c,c,a,1);term(c,b,b,a,-2);term(c,a,c,b,-2);term(b,b,0,c,1);term(b,a,0,c,-2);
    return ans;
}
int main(){
    // This cover extends past -2/5 using an exactly representable outer boundary.
    struct Box{I a,r;};std::vector<Box> q={{I(31./32,1),I(-.40625,-.0625)},{I(31./32,1),I(-.0625,0)}};
    unsigned long n=0,v=0;double min_cross=INFINITY,max_alpha=-INFINITY;
    while(!q.empty()){
       auto [a,r]=q.back();q.pop_back();++v;J g=kernel2(a,r);
       if(r.l>=-.0625&&g.ar.l>0){++n;min_cross=min(min_cross,g.ar.l);continue;}
       if(r.h<=-.0625&&g.a.h<0){++n;max_alpha=max(max_alpha,g.a.h);continue;}
       if(min(r.h-r.l,a.h-a.l)<1e-9){
        std::printf("failed %.10g %.10g %.10g %.10g, cross %.9g alpha %.9g\n",a.l,a.h,r.l,r.h,g.ar.l,g.a.h);return 1;}
       if(2*(a.h-a.l)>=r.h-r.l){
         double m=(a.l+a.h)/2;q.push_back({I(a.l,m),r});q.push_back({I(m,a.h),r});
       }else{
         double m=(r.l+r.h)/2;q.push_back({a,I(r.l,m)});q.push_back({a,I(m,r.h)});
       }
    }
    std::printf("high-level derivative: %lu leaves, %lu visits, min mixed lower %.9g, max alpha upper %.9g\n",n,v,min_cross,max_alpha);
}
