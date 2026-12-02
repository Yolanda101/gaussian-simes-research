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
constexpr int N=640, A=65536;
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

int main(){
 normal_table();
 for(int i=1;i<=N;i++){quant_lo[i]=cutoff(i,N,false);quant_hi[i]=cutoff(i,N,true);}
 const int c1=cutoff(1,3,false),c2=cutoff(2,3,false);
 const int B=cutoff(15,16,true);
 const int ranges[][7]={{10,788,1000,426,463,405,480},
                        {10,455,1000,763,793,404,480},
                        {788,455,641,504,598,658,748}};
 int sum=0;
 for(auto& row:ranges){
  int good=0;
  for(int i=1;i<N;i++)for(int j=1;j<N;j++){
   int xu=quant_hi[i],xl=quant_lo[i+1],yu=quant_hi[j],yl=quant_lo[j+1];
   int first=row[0]*B+row[2]*xu;
   int same=row[4]*xu+row[6]*yu;
   int opp=std::max(row[4]*xu-row[5]*yl,row[6]*yu-row[3]*xl);
   for(int z:{same,opp}){
    int second=row[1]*B+z;
    good+=(std::max(first,second)<1000*c1 && std::min(first,second)<1000*c2);
   }
  }
  sum+=good; std::cout<<good<<"/"<<2*N*N<<" ";
 }
 if(i64(sum)*10<=13LL*2*N*N || 25*B>2*S)throw std::runtime_error("endpoint lower bound failed");
 std::cout<<"sum "<<sum<<" / "<<2*N*N<<" ; cutoff "<<B<<"/"<<S<<"\n";
}
