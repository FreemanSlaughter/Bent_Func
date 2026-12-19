// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// AVX512BW. Supply n>=9, n<=30 and an upper and lower triangular
// symmetric uint32_t q[32][32], plus n linear terms and a constant.
// For each vector x where the low 16 output bits are zero, call hit(x).
// Example: speed48::solve<4>(n,constant,linear,q,hit).
#pragma once
#include<immintrin.h>
#include<cstdint>
#include<algorithm>
#include<cassert>
namespace speed48 {
using u=uint32_t;
using V=__m512i;
using V16=__m512i;
inline V rep(u a){return _mm512_set1_epi16(a);}
inline u ctz(u x){return __builtin_ctz(x);}
inline u zero(V x){return _mm512_cmpeq_epi16_mask(x,_mm512_setzero_si512());}
template<int t,int B> inline void fill(V x,V *d,V *c,V *p){
 if constexpr(t==0)c[0]=x;
 else {
   fill<t-1,B>(x,d,c,p);
   for(int j=0;j<(1<<(t-1));++j)c[j+(1<<(t-1))]=c[j]^d[t-1]^p[(1<<(t-1))+j];
 }
}
template<int B,typename Hit>
__attribute__((noinline)) void solve(int n, u z, const u *l,const u a[][32],Hit &hit){
 constexpr int M=5+B;
 assert(n>=M);
 auto c=rep(z);
 V ds[32];
 for(int j=0;j<n;j++){
   // First five variables vary within the 32 SIMD lanes.
   V r=rep(l[j]^(j>M?a[j][j-1]:0));
   for(int i=0;i<5 && i<j;i++)r^=_mm512_maskz_set1_epi16((0xffffffffu / ((1u<<(1<<i))+1))<<(1<<i),a[j][i]);
   if(j<5)c^=r&_mm512_maskz_set1_epi16((0xffffffffu / ((1u<<(1<<j))+1))<<(1<<j),-1);
   else ds[j]=r;
 }
 // For each outer Gray-code point enumerate the next B variables
 // by a binary tree, with p holding internal quadratic terms.
 V d[B],p[1<<B];
 for(int i=0;i<B;i++){
   d[i]=ds[5+i];
   p[1<<i]=_mm512_setzero_si512();
   for(int j=0;j<i;j++)for(int k=0;k<(1<<j);k++)p[(1<<i)+(1<<j)+k]=p[(1<<i)+k]^rep(a[5+i][5+j]);
 }
 u bound=1u<<(n-M);
 for(u k=1;;k++){
   if(balance::good[((k-1)^((k-1)>>1))>>balance::skip]){
   V vals[1<<B];
   fill<B,B>(c,d,vals,p);
   // Unsigned minima preserve whether any lane in the group is zero.
   V t=vals[0];
   for(int j=1;j<(1<<B);j++) t=_mm512_min_epu16(t,vals[j]);
   if(__builtin_expect(zero(t)!=0,0)){
     u base=((k-1)^((k-1)>>1))<<M;
     for(int j=0;j<(1<<B);j++)for(u i=zero(vals[j]);i;i&=i-1)hit(base|(j<<5)|ctz(i));
   }
   }
   if(k==bound)break;
   // At each repeated transition h, exactly one higher bit changed
   // since its previous flip. Update the low-B linear parts separately.
   u h=ctz(k)+M,s=k&(k-1);
   if(s)ds[h]^=rep(a[h][M+ctz(s)]);
   c^=ds[h];
   for(int j=0;j<B;j++)d[j]^=rep(a[h][j+5]);
 }
}
 }
