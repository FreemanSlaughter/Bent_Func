// Signed weight-three slice constraints for the magnitude-40 search.
// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#pragma once
#include <cstdint>
#include <cassert>
#include <algorithm>
#include <immintrin.h>

namespace weight3 {
using u=uint32_t;
using w=uint64_t;
using mask_t=__uint128_t;
constexpr int index[5]={3,5,6,8,9}; // z = 7,11,13,19,21 in increasing orbit order
inline int parity(u x) { return __builtin_parity(x); }
inline int low(u x) { return __builtin_ctz(x); }
inline int wt(mask_t x) { return __builtin_popcountll(x)+__builtin_popcountll(x>>64); }

// For each nonempty subset of F2^4, choose its first point and record a
// basis of the annihilator of the differences from that point. There are
// only 67 distinct annihilators. A coordinate in each quotient is packed
// in at most four bits.
struct Hull { uint8_t id, anchor; };
struct Space { u rank, image[16]; };
inline Hull hull[65536];
inline Space spaces[67];
inline w select_mask[16];
inline void init_hulls() {
   int count=0; u known[67];
   u odd[16]={};
   for(int a=0;a<16;a++){
      for(int x=0;x<16;x++) odd[a]|=u(parity(a&x))<<x;
      select_mask[a]=0;
      for(int i=0;i<4;i++) if(a>>i&1) select_mask[a]|=w(65535)<<(16*i);
   }
   for(u set=1;set<65536;set++){
      // a is constant on set iff the parities a.x are all zero or all one.
      u valid=1;
      for(int a=1;a<16;a++){
         u m=odd[a]&set;
         if(m==0 || m==set) valid|=1u<<a;
      }
      int id=0;
      while(id<count && known[id]!=valid) ++id;
      if(id==count){
         assert(count<67);
         known[count++]=valid;
         auto &s=spaces[id];
         s=Space{};
         u span=1;
         while(u next=valid&~span){
            int a=low(next);
            for(u rest=span;rest;rest&=rest-1)span|=1u<<(low(rest)^a);
            for(int x=0;x<16;x++)s.image[x]|=u(parity(a&x))<<s.rank;
            ++s.rank;
         }
      }
      hull[set]={uint8_t(id),uint8_t(low(set))};
   }
   assert(count==67);
}

struct alignas(64) Columns { u x[32]; };
struct Slice {
   // Each 64-bit entry stores four 16-bit masks, one for each possible
   // target -24,-8,8,24. Their bit positions are the 16 B changes.
   alignas(64) w accepted[1<<14];
   Columns equations[67];
   u idx=0, toggle[25];

   void init(const mask_t e[61][19],int j){
      // First four basis elements are B changes; the remaining fourteen
      // represent A modulo them. Record both components of each A column.
      mask_t pivot[128]={},basis[18]={};
      u label[128]={},B[30];
      int rank=0;
      auto insert=[&](mask_t x){
         u c=0;
         mask_t original=x;
         while(x){
            int bit=w(x)?__builtin_ctzll(w(x)):64+__builtin_ctzll(w(x>>64));
            if(!pivot[bit]){
               assert(rank<18);
               pivot[bit]=x;label[bit]=c^(1u<<rank);
               basis[rank]=original;
               return 1u<<rank++;
            }
            x^=pivot[bit];c^=label[bit];
         }
         return c;
      };
      for(int i=0;i<30;i++) B[i]=insert(e[i+26][j]);
      assert(rank==4);
      for(int i=0;i<25;i++)toggle[i]=insert(e[i+1][j]);
      assert(rank==18);
      for(int i=56;i<=60;i++)assert(e[i][j]==0);
      idx=0;
      for(int id=0;id<67;id++){
         auto &r=equations[id];
         for(int i=0;i<30;i++)r.x[i]=spaces[id].image[B[i]];
         r.x[30]=r.x[31]=0;
      }
      mask_t changes[16]={};
      for(u c=1;c<16;c++)changes[c]=changes[c&(c-1)]^basis[low(c)];
      mask_t p=e[0][j];
      for(u k=0;k<(1<<14);k++){
         if(k)p^=basis[4+low(k)];
         w ok=0;
         for(int b=0;b<16;b++){
            int m=128-2*wt(p^changes[b]);
            if(m>=-24 && m<=24 && (m+24)%16==0)ok|=w(1)<<(m+24+b);
         }
         accepted[k^(k>>1)]=ok;
      }
   }
};
inline Slice s[5];

inline void custom_init(const mask_t e[61][19]){
   init_hulls();
   for(int i=0;i<5;i++)s[i].init(e,index[i]);
}
inline void step(int bit){
   for(auto &a:s)a.idx^=a.toggle[bit];
}

// width counts used low bits. Any excess rows beyond 32 may safely be
// dropped. Returns false only if one target set is unattainable.
inline bool add_constraints(u *vals,u &rhs,int &width,const int *targets){
   assert(width>=0 && width<=32);
   __m512i v0=_mm512_setzero_si512(),v1=v0;
   int start=width;
   for(int i=0;i<5;i++){
      auto &a=s[i]; int j=index[i];
      assert(0<=targets[j] && targets[j]<16);
      w t=a.accepted[a.idx>>4]&select_mask[targets[j]];
      u ok=u(t)|u(t>>32);
      ok=(ok|(ok>>16))&65535;
      if(!ok)return false;
      if(width==32)continue;
      auto h=hull[ok];
      auto &sp=spaces[h.id];
      if(!sp.rank)continue;
      rhs|=sp.image[h.anchor^(a.idx&15)]<<width;
      auto &r=a.equations[h.id];
      auto m=_mm_cvtsi32_si128(width);
      v0|=_mm512_sll_epi32(_mm512_load_si512(r.x),m);
      v1|=_mm512_sll_epi32(_mm512_load_si512(r.x+16),m);
      width=std::min(32,width+int(sp.rank));
   }
   if(width!=start){
      _mm512_storeu_si512(vals,v0|_mm512_loadu_si512(vals));
      _mm512_mask_storeu_epi32(vals+16,0x3fff,v1|_mm512_maskz_loadu_epi32(0x3fff,vals+16));
   }
   return true;
}
} // namespace weight3
