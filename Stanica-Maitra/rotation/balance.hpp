// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// For the magnitude-40 check, apply the derivative test at the all-ones
// direction to whole blocks of inner choices.
#pragma once
#include <cstdint>
#include <cassert>
#include <algorithm>
namespace balance {
using u=uint32_t;
using w=uint64_t;
using mask=__uint128_t;
inline u tab[5][64], neg, one,two,four;
inline int skip;
inline uint8_t good[128];
inline w reverse(w x){
    x=__builtin_bswap64(x);
    x=(x>>4&0x0f0f0f0f0f0f0f0fUL)|((x&0x0f0f0f0f0f0f0f0fUL)<<4);
    x=(x>>2&0x3333333333333333UL)|((x&0x3333333333333333UL)<<2);
    return (x>>1&0x5555555555555555UL)|((x&0x5555555555555555UL)<<1);
}
inline void init(const mask e[61][19]){
  for(int i=0;i<30;i++){
    u code=0;
    for(int j=0;j<18;j++){
      mask v=e[26+i][j];w d=w(v)^reverse(v>>64);
      assert(d==0||d==~w(0));
      code|=(d&1)<<j;
    }
    for(int k=0;k<64;k++)if(k>>(i%6)&1)tab[i/6][k]^=code;
  }
  for(int i=56;i<=60;i++)for(int j=0;j<19;j++)assert(!e[i][j]||e[i][j]==~mask(0));
}
inline u signs(u v){
  return tab[0][v&63]^tab[1][(v>>6)&63]^tab[2][(v>>12)&63]^tab[3][(v>>18)&63]^tab[4][v>>24];
}
inline void measure(const mask *p){
  one=two=four=neg=0;
  for(int j=0;j<18;j++){
    int s=128-4*__builtin_popcountll(w(p[j])^reverse(p[j]>>64));
    assert(s%32==0);
    if(s<0){neg|=1u<<j;s=-s;}
    if(s==32)one|=1u<<j;
    else if(s==64)two|=1u<<j;
    else if(s==128)four|=1u<<j;
    else assert(!s);
  }
}
inline int wt(u v){
  return __builtin_popcount(v&one)+2*__builtin_popcount(v&two)+4*__builtin_popcount(v&four);
}
inline bool split(u off,u *sol,int n){
  if(n<15){skip=31;good[0]=1;return true;}
  u vec[18]={},lab[18],basis[7],proj[7],sums[128];
  int k=0,r=0;
  for(int j=0;j<n;j++){
    u x=sol[j],t=signs(x)&(one|two|four);
    while(t){
      int a=__builtin_ctz(t);
      if(!vec[a]){
        vec[a]=t;lab[a]=x;
        assert(r<7);basis[r]=x;proj[r++]=t;break;
      }
      t^=vec[a];x^=lab[a];
    }
    if(!t)sol[k++]=x;
  }
  assert(k+r==n);
  for(int i=0;i<r;i++)sol[k+i]=basis[i];
  if(k<9){skip=31;good[0]=1;return true;}
  skip=k-9;
  sums[0]=neg^signs(off);
  for(int i=0;i<r;i++)for(int j=0;j<1<<i;j++)sums[j+(1<<i)]=sums[j]^proj[i];
  int target=wt(~0u),ok=0;
  for(int i=0;i<1<<r;i++){
    good[i]=(2*wt(sums[i])==target);
    ok+=good[i];
  }
  return ok;
}
}
