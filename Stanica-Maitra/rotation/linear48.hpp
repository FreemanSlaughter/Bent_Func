// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#pragma once
#include<immintrin.h>
#include<cstdint>
#include<cassert>
namespace speed48 {
using u=uint32_t;using V=__m512i;
// Solve vector-valued binary equation by SIMD column reduction. Input vals
// length 32 holds the first n columns, each packed into m low bits. Set
// n<=31. Returns number free or -1. RHS is stored in the last slot locally.
inline int linear(int n, int m, const u *vals,u rhs,u *sol, u &offset){
  assert(n>0 && n<=31 && m<=32);
  u mask=(1u<<n)-1;
  V L=_mm512_maskz_loadu_epi32(mask,vals),R=_mm512_maskz_loadu_epi32(mask>>16,vals+16);
  R=_mm512_mask_set1_epi32(R,0x8000,rhs);
  V X=_mm512_maskz_mov_epi32(mask,_mm512_setr_epi32(1,2,4,8,16,32,64,128,256,512,1024,2048,4096,8192,16384,32768));
  V Y=_mm512_maskz_mov_epi32(mask>>16,_mm512_slli_epi32(_mm512_setr_epi32(1,2,4,8,16,32,64,128,256,512,1024,2048,4096,8192,16384,32768),16));
  V bit=_mm512_set1_epi32(1);
  for(int i=0;i<m;i++,bit=_mm512_add_epi32(bit,bit)){
    __mmask16 A=_mm512_test_epi32_mask(L,bit),B=_mm512_test_epi32_mask(R,bit);
    u idx=A|(u(B)<<16);
    if(!idx)continue;
    if(idx==0x80000000u)return -1;
    V ind=_mm512_set1_epi32(__builtin_ctz(idx));
    V a=_mm512_permutex2var_epi32(L,ind,R), b=_mm512_permutex2var_epi32(X,ind,Y);
    L=_mm512_mask_xor_epi32(L,A,L,a);
    R=_mm512_mask_xor_epi32(R,B,R,a);
    X=_mm512_mask_xor_epi32(X,A,X,b);
    Y=_mm512_mask_xor_epi32(Y,B,Y,b);
  }
  auto x=_mm512_test_epi32_mask(X,X);
  auto y=_mm512_test_epi32_mask(Y,Y)&0x7fff;
  _mm512_mask_compressstoreu_epi32(sol,x,X);
  _mm512_mask_compressstoreu_epi32(sol+__builtin_popcount(x),y,Y);
  offset=_mm_extract_epi32(_mm512_extracti32x4_epi32(Y,3),3);
  return __builtin_popcount(x)+__builtin_popcount(y);
}
}
