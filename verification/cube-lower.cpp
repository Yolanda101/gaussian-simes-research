#include <mpfr.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <string>

// Normal arguments use multiples of 1/S; probabilities use multiples of 1/P.
constexpr int S=2048, K=8*S, P=1000000000;
constexpr int A=65536, D=9000;
#ifndef BOX_RADIUS
#define BOX_RADIUS 90
#endif
constexpr int E=BOX_RADIUS, b_lo=7000-E, b_hi=7000+E, c_lo=4000-2*E, c_hi=4000+2*E;
int s_lo, s_hi;
int tail_lo[K+1],tail_hi[K+1];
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

using big=__int128_t;
// Uniform marginal p-values are placed on U equally spaced grid points.
constexpr int U=3*A, J=240;
int tail_lower(int n,int d){ return P-tail_upper(-n,d); }
int fold(int cut,int mu,bool upper){
 int l=D*cut-mu,r=D*cut+mu;
 if(upper) return std::min<i64>(P,i64(tail_upper(l,l>=0?s_hi:s_lo))+tail_upper(r,s_hi));
 return tail_lower(l,l>=0?s_lo:s_hi)+tail_lower(r,s_lo);
}
// Lower bound on the Bonferroni sum of single-crossing indicators minus
// the Simes rejection indicator, averaged over the independent latent X,Y.
big deficit(int a){
 std::array<int,4> lcut{},ucut{};
 for(int k=1;k<=3;k++){lcut[k]=cutoff(k*a,U,false);ucut[k]=cutoff(k*a,U,true);}
 // Insert the three cutoff probabilities exactly. Cubic spacing resolves the tail.
 std::vector<int> g={0,U,a,2*a,3*a}; for(int i=1;i<J;i++)g.push_back(i64(U)*i*i*i/(i64(J)*J*J));
 std::sort(g.begin(),g.end());g.erase(std::unique(g.begin(),g.end()),g.end());
 int n=g.size()-1;
 std::vector<int> ql(n),qh(n),w(n);
 for(int i=0;i<n;i++){ql[i]=cutoff(g[i+1],U,false);qh[i]=g[i]?cutoff(g[i],U,true):K;w[i]=g[i+1]-g[i];}
 auto minclass=[&](int x){for(int k=1;k<=3;k++)if(x>=ucut[k])return 4-k;return 0;};
 auto maxclass=[&](int x){for(int k=1;k<=3;k++)if(x>=lcut[k])return 4-k;return 0;};
 big total=0;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
  i64 wgt=i64(w[i])*w[j];
  if(!i||!j){ total-=big(2)*P*wgt;continue;}
  int x=qh[i],y=qh[j],xl=ql[i],yl=ql[j];
  // sqrt(1-rho12^2) >= (D-1)/D for E<=90.
  int zlo=std::max(0,((D-1)*yl-E*x)/D),zhi=y+(E*x+D-1)/D;
  // X classes can be read exactly from p-value edges in the partition.
  int ix=(g[i+1]<=a)?3:((g[i+1]<=2*a)?2:((g[i+1]<=3*a)?1:0));
  int zmin=minclass(zlo),zmax=maxclass(zhi);
  if(ix==0&&zmax==0)continue;
  // Envelopes for the conditional absolute mean of Z3 at the two sign choices.
  int mh[]={b_hi*x+c_hi*y,std::max(b_hi*x-c_lo*yl,c_hi*y-b_lo*xl)};
  int ml[]={b_lo*xl+c_lo*yl,std::max({0,b_lo*xl-c_hi*y,c_lo*yl-b_hi*x})};
  for(int o=0;o<2;o++){
   int term=2*P;
   for(int iy=zmin;iy<=zmax;iy++){
    // Classes 0,1,2,3 respectively cross no cutoff, the third, second or first.
    // In this branch the two conditioned coordinates already force rejection.
    if(ix>=3||iy>=3||std::min(ix,iy)>=2){
      term=std::min(term,((ix>=3)+(iy>=3)-1)*P+fold(ucut[1],ml[o],false));
      continue;
    }
    // Otherwise the third coordinate must cross the cutoff with index rk.
    int rk=std::min(ix,iy)>=1?3:(std::max(ix,iy)>=2?2:1); if(rk==1){term=std::min(term,0);continue;}
    term=std::min(term,fold(ucut[1],ml[o],false)-fold(lcut[rk],mh[o],true));
   }
   total+=big(term)*wgt;
  }
 }
 return total;
}
const big den=big(2)*U*U*P;
int covered=0;
big min_margin=den*A;
std::string digits(big x) {
 if(x==0) return "0";
 std::string out;
 while(x>0) { out.push_back(char('0'+x%10)); x/=10; }
 std::reverse(out.begin(),out.end());
 return out;
}
big gcd128(big a,big b){while(b){big r=a%b;a=b;b=r;}return a;}
void cover(int low,int high){
 // Monotonicity gives F(v)<=F(high/A) throughout every accepted level cell.
 big margin=A*deficit(high)-den*(high-low);
 if(margin>0){++covered;min_margin=std::min(min_margin,margin);return;}
 if(high-low<=1)throw std::runtime_error("uncovered grid cell ending at "+std::to_string(high));
 int mid=(high+low)/2;cover(low,mid);cover(mid,high);
}
int main(){
 if(E<1||E>90)throw std::runtime_error("unsupported E");
 int low2=D*D-b_hi*b_hi-c_hi*c_hi,high2=D*D-b_lo*b_lo-c_lo*c_lo;
 while((s_lo+1)*(s_lo+1)<=low2)++s_lo;while(s_hi*s_hi<high2)++s_hi;normal_table();
 cover(A/128,A/8);
 big g=gcd128(min_margin,den*A);
 std::cout<<"certified 1/128 <= alpha <= 1/8 in "<<covered<<" intervals\n"
          <<"minimum rational margin "<<digits(min_margin/g)<<"/"<<digits(den*A/g)<<"\n";
}
