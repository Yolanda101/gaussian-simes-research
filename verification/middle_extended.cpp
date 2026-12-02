#include <mpfr.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

// Normal arguments use multiples of 1/S; probabilities use multiples of 1/P.
constexpr int S=2048, K=8*S, P=1000000000;
constexpr int N=640, A=65536, D=9000;
#ifndef BOX_RADIUS
#define BOX_RADIUS 90
#endif
constexpr int E=BOX_RADIUS, b_lo=7000-E, b_hi=7000+E, c_lo=4000-2*E, c_hi=4000+2*E;
int s_lo, s_hi;
int tail_lo[K+1],tail_hi[K+1],quant_lo[N+1],quant_hi[N+1];
using i64=std::int64_t;
void normal_table(){
 mpfr_t root_lo,root_hi,x,y;
 mpfr_inits2(112,root_lo,root_hi,x,y,(mpfr_ptr)0);
 mpfr_sqrt_ui(root_lo,2,MPFR_RNDD); mpfr_sqrt_ui(root_hi,2,MPFR_RNDU);
 for(int k=0;k<=K;k++){
  for(int upper=0;upper<=1;upper++){
   auto dir=upper?MPFR_RNDU:MPFR_RNDD;
   mpfr_set_ui(x,k,MPFR_RNDN); mpfr_div_ui(x,x,S,MPFR_RNDN);
   // erfc decreases in its argument.
   mpfr_div(x,x,upper?root_hi:root_lo,upper?MPFR_RNDD:MPFR_RNDU);
   mpfr_erfc(y,x,dir); mpfr_mul_ui(y,y,P,dir); mpfr_div_2ui(y,y,1,dir);
   (upper?tail_hi:tail_lo)[k]=mpfr_get_ui(y,dir);
  }
 }
 mpfr_clears(root_lo,root_hi,x,y,(mpfr_ptr)0);
}
// Enclose q with 2 normal_tail(q)=u/v, for u>=1.
int cutoff(int u,int v,bool upper){
 if(u==v)return 0;
 int lo=0,hi=K;
 while(hi-lo>1){
  int mid=(hi+lo)/2;
  bool left= upper ? 2LL*tail_hi[mid]*v>i64(u)*P
                   : 2LL*tail_lo[mid]*v>=i64(u)*P;
  if(left) lo=mid; else hi=mid;
 }
 if(2LL*tail_hi[K]*v>i64(u)*P)throw std::runtime_error("cutoff out of range");
 return upper?hi:lo;
}
// Upper bound on normal tail at rational argument n/d in grid units.
int tail_upper(int n,int d){
 int k=n>=0?n/d:-((-n+d-1)/d);
 if(k>=K)return tail_hi[K];
 if(k<=-K)return P;
 return k>=0?tail_hi[k]:P-tail_lo[-k];
}
// For independent X,Y,W use Z1=X,Z2=a X+sqrt(1-a^2)Y, Z3=b X+c Y+s W.
// Covariances lie within E/D of (0,7/9,4/9) in their three entries.
// Then |a| <= E/D, b in [b_lo,b_hi]/D, c in [c_lo,c_hi]/D; s=sqrt(1-b^2-c^2).
i64 rejection_upper(int a){
 std::array<int,4> c{};
 for(int k=1;k<=3;k++) c[k]=cutoff(k*a,3*A,false);
 i64 total=0;
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  // The two possible signs of Y relative to X have equal conditional weights.
  if(i==0||j==0){ total+=2LL*P; continue; }
  const int x=quant_hi[i], y=quant_hi[j];
  const int z2=y+(E*x+D-1)/D;
  if(x>=c[1]||z2>=c[1]||(x>=c[2]&&z2>=c[2])){
   total+=2LL*P;continue;
  }
  const int rank=(x>=c[3]&&z2>=c[3])?3:((x>=c[2]||z2>=c[2])?2:1);
  const int same=b_hi*x+c_hi*y;
  const int opp=std::max(b_hi*x-c_lo*quant_lo[j+1], c_hi*y-b_lo*quant_lo[i+1]);
  for(int mu:{same,opp}){
   // Use that the folded Gaussian tail increases with the absolute mean.
   const int left=D*c[rank]-mu, right=D*c[rank]+mu;
   i64 prob=i64(tail_upper(left,left>=0?s_hi:s_lo))+tail_upper(right,s_hi);
   total+=std::min<i64>(P,prob);
  }
 }
 return total;
}
int covered=0; i64 min_slack=INT64_MAX;
// Prove F(alpha)<=alpha-1/500 on [1/8,15/16].
void cover(int low,int high){
 const i64 den=2LL*N*N*P;
 const i64 bound=rejection_upper(high);
 using big=__int128_t;
 if(big(500)*A*bound<=big(500*low-A)*den){
  covered++;
  min_slack=std::min(min_slack,i64((big(low)*den-big(bound)*A)/A));
  return;
 }
 if(high-low<=1)throw std::runtime_error("uncovered testing level");
 int mid=(high+low)/2;cover(low,mid);cover(mid,high);
}
int main(){
 if(E<1 || E>90)throw std::runtime_error("unsupported covariance radius");
 int low2=D*D-b_hi*b_hi-c_hi*c_hi, high2=D*D-b_lo*b_lo-c_lo*c_lo;
 s_lo=0;while((s_lo+1)*(s_lo+1)<=low2)++s_lo;
 s_hi=s_lo;while(s_hi*s_hi<high2)++s_hi;
 if(s_lo<=0)throw std::runtime_error("degenerate residual");
 normal_table();
 for(int i=1;i<=N;i++){quant_lo[i]=cutoff(i,N,false);quant_hi[i]=cutoff(i,N,true);}
 cover(A/8,15*A/16);
 std::cout<<"certified intervals "<<covered<<" on [1/8,15/16]\n";
 std::cout<<"minimum certified margin >= "<<min_slack<<"/"<<2LL*N*N*P<<"\n";
}
