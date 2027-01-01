// Outer corrections on L=0. Compile as C++17 with optimization.
#include<bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
using B=unsigned long long;
int main(){
 B L=0,do1=1ULL<<63;B c[128]={},q[32768]={};B p[15]={};
 for(int e=0;e<64;e++){
  B b=1ULL<<e;
  if(!(__builtin_popcount(e)&2))L|=b;
  for(int i=0;i<128;i++)if(dot(e+64,i))c[i]|=b;
  int k=0;
  for(int i=0;i<6;i++)for(int j=0;j<i;j++){if(e>>i&e>>j&1)p[k]|=b;k++;}
 }
 int A[16],Q[16];
 for(int y=0;y<16;y++){Q[y]=(__builtin_popcount(y)+1)/2%2;A[y]=!y;}
 int mn[]={INT_MAX,INT_MAX,INT_MAX};
 int ct[]={0,0,0};
 // Fix one pair coefficient to zero modulo adding L.
 for(int i=0;i<16384;i++){
  if(i)q[i]=q[i&(i-1)]^p[__builtin_ctz(i)];
  for(int t=0;t<128;t++){
   B w=(q[i]^c[t]^do1)&~L;
   int j=__builtin_popcountll(w);if(j>9)continue;
   for(int a=1;a<128;a++){
    if(__builtin_popcountll(c[a]&L)!=16)continue;
    int u=__builtin_popcountll(c[a]&w);
    for(int s:{0,17,19}){
     int idx=s==19&&j==1?0:j==5?1:(s!=19&&u<=2)?2:-1;
     if(idx<0)continue;
     Vec z{};
     for(int e=0;e<64;e++)if(!(L>>e&1)){
      int b=c[a]>>e&1;
      for(int y=0;y<16;y++)if(b^Q[y]){
       int v=A[y]^dot(16+y,b?0:s)^(w>>e&1)^(s==19&&(y&3)==3);
       z[e*16+y]=1-2*v;
      }
     }
     int d=64*296-4*fw(z.data());ct[idx]++;
     mn[idx]=min(mn[idx],d);
    }
   }
  }
 }
 for(int i=0;i<3;i++){
  cout<<"Class "<<i<<" comparisons "<<ct[i]<<" minimum delta "<<mn[i]<<endl;
  assert(ct[i]&&mn[i]>5440);
 }
}
