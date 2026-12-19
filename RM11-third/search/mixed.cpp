// g++ -O3 -march=native -std=c++20 mixed.cpp -o mixed
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
using namespace std;
constexpr int N=512;
const string seeds[]={
"68B7EF2DA03B0D3EA00DB6A96DD99AEAFDB9C842B6D5DC8C4526CE0DD29020DB"
"B75FE3314568344E73688FF0CB2482E065231869E1AA4583765CC491F8A8DB12",
"125425D30A398F36508C06817BEE122E250D973314F976AED58A3EA9120DA4FE"
"0E4D4575C42DD0426365EBA7FC5F45BE9B2F336981B5E1863618F49474F6FE00",
"3740B6A118A1E19642A85E2B7E2F3C3CB65FA0D95EC9DB1EA92BDB3666185AE0"
"087F5FE6E0757106A12FC918754C40E8A1BCCB7A714032A8961456E066E8A801"};
alignas(64) short W[4*N][4*N], s[4*N], t[4*N], f[4*N];
int base[3][N],sp[3][N];
int chi(int x,int u){return 1-2*(popcount(unsigned(x&u))%2);}
void init(){
 for(int i=0;i<3;i++){
  for(int x=0;x<N;x++)base[i][x]=1-2*((stoi(seeds[i].substr(127-x/4,1),nullptr,16)>>(x%4))&1);
  for(int u=0;u<N;u++)for(int x=0;x<N;x++)sp[i][u]+=chi(u,x)*base[i][x];
 }
 for(int i=0;i<4*N;i++)for(int j=0;j<4*N;j++)W[i][j]=chi(i,j);
}
mt19937 rng(616179);
int main(int argc,char **argv){
 init();
 int runs=argc>1?atoi(argv[1]):8,steps=argc>2?atoi(argv[2]):30000;
 for(int a=0;a<3;a++)for(int b=a+1;b<3;b++){
  array<pair<int,int>,N> scores;
  for(int h=0;h<N;h++){
   int n=0;for(int i=0;i<N;i++)n+=abs(sp[a][i])==28&&abs(sp[b][i^h])==28;
   scores[h]={n,h};
  }
  sort(scores.begin(),scores.end());
  for(int ri:{0,255,511}){
   auto [overlap,h]=scores[ri];
   int best=1000000000,bestPeak=99999,n56=0;
   int accepted=0;
   for(int k=0;k<runs;k++){
    for(int i=0;i<4*N;i++){
     int x=i%N;f[i]=i<2*N?base[a][x]:base[b][x]*chi(h,x)*(i<3*N?1:-1);
    }
    // Ordering x + 512*y0 + 1024*y1 gives Walsh A for v0=0, (-1)^v1 B for v0=1.
    for(int i=0;i<4*N;i++)s[i]=((i/N)&1)?sp[b][(i%N)^h]*(i>=3*N?-1:1):sp[a][i%N];
    if(!k)for(int i=0;i<N*4;i++){
     int v=0;for(int j=0;j<N*4;j++)v+=f[j]*W[j][i];assert(v==2*s[i]);
    }
    int cap=23+k%4;
    auto energy=[&](short* v){
     int e=0;
     for(int i=0;i<4*N;i++){
      int r=abs(v[i]),q=max(r-27,0),d=max(r-cap,0);
      e+=q*q*3+d*d;
     }
     return e;
    };
    int e=energy(s); double start=320*(1<<(k%3)),ratio=log(15/start)/steps;
    for(int step=0;step<steps;step++){
     int mode=rng()%8;
     int i=rng()%(4*N),j=mode<3?i:mode<6?i^((1+rng()%3)*N):rng()%(4*N);
     int fi=f[i],fj=j==i?0:f[j];
     for(int z=0;z<4*N;z++)t[z]=s[z]-fi*W[i][z]-fj*W[j][z];
     int q=energy(t);
     int p=0;
     for(auto x:t)p=max(p,abs(x));
     if(p<=28)n56++;
     if(p<=bestPeak){
      int v=0;
      for(auto x:t)v+=(abs(x)==p);
      if(p<bestPeak||v<best){
       bestPeak=p;best=v;
       printf("best %d %d %d %d %d %d %d ",a,b,h,k,step,2*p,v);
       for(int z=4*N-1;z>=0;z-=4){
        int d=0;for(int r=z;r>z-4;r--)d=2*d+((f[r]<0)^(r==i||r==j));
        printf("%x",d);
       }
       printf("\n");fflush(stdout);
      }
     }
     if(q<=e||rng()/4294967296.<exp((e-q)/(start*exp(ratio*step)))){
      e=q;f[i]*=-1;if(j!=i)f[j]*=-1;
      memcpy(s,t,sizeof(s));accepted++;
     }
    }
   }
   printf("summary %d %d %d %d %d %d %d %d %d %d\n",a,b,h,overlap,runs,steps,accepted,n56,2*bestPeak,best);fflush(stdout);
  }
 }
}
