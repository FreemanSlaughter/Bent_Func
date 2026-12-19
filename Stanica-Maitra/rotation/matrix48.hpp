// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#pragma once
#include "linear48.hpp"
namespace speed48 {
// Pull a packed quadratic system back along an affine parametrization.
// Build X from the kernel generators followed by the offset. If Q is
// strictly upper triangular, we need XQX^t, with the last row of XQ
// modified by adding the linear coefficients L. Its diagonal evaluates
// the homogeneous quadratic parts, except for the last entry which also
// includes the linear part at the offset. Polarize by adding the
// transpose. The final column then adjusts the new linear coefficients.
struct Matrix {
 V tab[5][64][2];
 // Input upper triangle Q on 30 variables, lower and diagonal ignored.
 void init(const u Q[][32]){
   for(int i=0;i<5;i++) {
     tab[i][0][0]=tab[i][0][1]=_mm512_setzero_si512();
     for(int k=1;k<64;k++){
       int j=i*6+__builtin_ctz(k);
       u m=~((1u<<(j+1))-1);
       for(int p=0;p<2;p++)tab[i][k][p]=tab[i][k&(k-1)][p]^_mm512_maskz_loadu_epi32(m>>(16*p),Q[j]+p*16);
     }
   }
 }
 static inline void trans(const V *x,V *y) {
   V a[16],b[16];
   #pragma GCC unroll 8
   for(int i=0;i<16;i+=2){
     a[i]=_mm512_unpacklo_epi32(x[i],x[i+1]);
     a[i+1]=_mm512_unpackhi_epi32(x[i],x[i+1]);
   }
   #pragma GCC unroll 4
   for(int i=0;i<16;i+=4){
     b[i]=_mm512_unpacklo_epi64(a[i],a[i+2]);
     b[i+1]=_mm512_unpackhi_epi64(a[i],a[i+2]);
     b[i+2]=_mm512_unpacklo_epi64(a[i+1],a[i+3]);
     b[i+3]=_mm512_unpackhi_epi64(a[i+1],a[i+3]);
   }
   #pragma GCC unroll 4
   for(int j=0;j<4;j++){
     auto A=_mm512_shuffle_i32x4(b[j],b[j+4],0x44);
     auto B=_mm512_shuffle_i32x4(b[j],b[j+4],0xee);
     auto C=_mm512_shuffle_i32x4(b[j+8],b[j+12],0x44);
     auto D=_mm512_shuffle_i32x4(b[j+8],b[j+12],0xee);
     y[j]=_mm512_shuffle_i32x4(A,C,0x88);
     y[j+4]=_mm512_shuffle_i32x4(A,C,0xdd);
     y[j+8]=_mm512_shuffle_i32x4(B,D,0x88);
     y[j+12]=_mm512_shuffle_i32x4(B,D,0xdd);
   }
 }
 static inline V row(const V *x, u s) {
   V t=_mm512_setzero_si512();
   for(;s;s&=s-1)t^=x[__builtin_ctz(s)];
   return t;
 }
 inline void rows(const u *x,int n,const u *L,V *r)const{
   V a[16],b[16];
   for(int i=0;i<n;i++){
     u s=x[i];
     auto m=tab[0][s&63],p=tab[1][(s>>6)&63],q=tab[2][(s>>12)&63],t=tab[3][(s>>18)&63],w=tab[4][(s>>24)&63];
     a[i]=m[0]^p[0]^q[0]^t[0]^w[0];
     b[i]=m[1]^p[1]^q[1]^t[1]^w[1];
   }
   if(L){
     a[n-1]^=_mm512_loadu_si512(L);
     b[n-1]^=_mm512_loadu_si512(L+16);
   }
   for(int i=n;i<16;i++) a[i]=b[i]=_mm512_setzero_si512();
   trans(a,r);trans(b,r+16);
 }
 // First n-1 words of x are basis vectors, x[n-1] the offset.
 template<class Reduce> __attribute__((noinline))
 u apply(const u *x,int n,const u *L,u c,u R[][32],Reduce reduce)const{
   assert(n>=1 && n<=31);
   if(n>16)return big(x,n,L,c,R,reduce);
   V tmp[32],val[16],dual[16];
   rows(x,n,L,tmp);
   alignas(64) u diag[16]={};
   for(int i=0;i<n;i++){
     val[i]=row(tmp,x[i]);
     diag[i]=u(uint64_t(val[i][i/2])>>(32*(i&1)));
   }
   for(int i=n;i<16;i++) val[i]=_mm512_setzero_si512();
   trans(val,dual);
   for(int i=0;i<n-1;i++)_mm512_storeu_si512(R[i],reduce(val[i]^dual[i]));
   _mm512_storeu_si512(R[31],reduce(val[n-1]^dual[n-1]^_mm512_load_si512(diag)));
   return diag[n-1]^c;
 }
 // For 16 or more free variables use four 16-by-16 blocks.
 template<class Reduce> __attribute__((noinline))
 u big(const u *x,int n,const u *L,u c,u R[][32],Reduce reduce)const{
   V tmp[32],val[2][32],dual[2][32];
   alignas(64) u diag[32]={};
   for(int b=0;b<2;b++){
     rows(x+16*b,b?n-16:16,b?L:nullptr,tmp);
     for(int i=0;i<n;i++) val[b][i]=row(tmp,x[i]);
     for(int i=n;i<32;i++) val[b][i]=_mm512_setzero_si512();
     for(int i=0;i<16;i++)diag[16*b+i]=u(uint64_t(val[b][16*b+i][i/2])>>(32*(i&1)));
     trans(val[b],dual[0]+16*b);
     trans(val[b]+16,dual[1]+16*b);
   }
   for(int b=0;b<2;b++){
     for(int i=0;i<n-1;i++)_mm512_storeu_si512(R[i]+16*b,reduce(val[b][i]^dual[b][i]));
     _mm512_storeu_si512(R[31]+16*b,reduce(val[b][n-1]^dual[b][n-1]^_mm512_load_si512(diag+16*b)));
   }
   return diag[n-1]^c;
 }
};
}
