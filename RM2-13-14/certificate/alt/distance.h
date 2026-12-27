#pragma once
#include <bits/stdc++.h>
#include <immintrin.h>
using namespace std;
using V=__m512i;
using u32=uint32_t;
using u64=uint64_t;
static inline int pc(u32 x){return __builtin_popcount(x);}
static inline int par(u32 x){return __builtin_parity(x);}
static inline int bit(u32 x){return __builtin_ctz(x);}
template<int M>struct alignas(64) Quad {
 static constexpr int N=1<<M, W=N/32, L=M*(M-1)/2;
 u32 q[W]={};
 Quad operator^(const Quad &other)const{Quad a;for(int i=0;i<W;i++)a.q[i]=q[i]^other.q[i];return a;}
 void set(int i){q[i/32]|=1u<<(i%32);}
 bool operator[](int i)const{return q[i/32]>>(i%32)&1;}
};
template<int M>struct Engine {
 static constexpr int N=1<<M, W=N/32, L=M*(M-1)/2;
 using Q=Quad<M>;
 alignas(64) short perm[32][32];
 struct alignas(64) Array {
  union{V v[W];short x[N];};
  int mx;
 };
 Engine(){
  for(int i=0;i<32;i++)for(int k=0;k<32;k++)perm[i][k]=i^k;
 }
 inline V stage(V x,int d,unsigned mask)const{
  V y=_mm512_permutexvar_epi16(_mm512_load_si512(perm[d]),x);
  return _mm512_add_epi16(y,_mm512_mask_sub_epi16(x,mask,_mm512_setzero_si512(),x));
 }
 inline int transform(const Q &z,Array &r)const{
  V h[W];
  for(int k=0;k<W;k++){
   V v=_mm512_mask_mov_epi16(_mm512_set1_epi16(1),z.q[k],_mm512_set1_epi16(-1));
   v=stage(v,1,0xaaaaaaaa);
   v=stage(v,2,0xcccccccc);
   v=stage(v,4,0xf0f0f0f0);
   v=stage(v,8,0xff00ff00);
   h[k]=stage(v,16,0xffff0000);
  }
  for(int d=1;d<W;d*=2)for(int j=0;j<W;j+=2*d)for(int i=j;i<j+d;i++){
   V x=h[i],y=h[i+d];h[i]=_mm512_add_epi16(x,y);h[i+d]=_mm512_sub_epi16(x,y);
  }
  V peak=_mm512_setzero_si512();
  for(int i=0;i<W;i++){
   r.v[i]=_mm512_abs_epi16(h[i]);peak=_mm512_max_epi16(peak,r.v[i]);
  }
  peak=_mm512_max_epi16(peak,_mm512_slli_epi32(peak,16));
  return r.mx=_mm512_reduce_max_epu32(peak)>>16;
 }
};
