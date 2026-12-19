// Build with g++ -O3 -std=c++20 -march=native subgroups.cpp -o subgroups
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
constexpr int N=2048;
using Perm=array<int,N>;
int mul(int x,int t,int poly,int n){
 for(int i=0;i<t;i++) { x<<=1; if (x&(1<<n)) x^=poly; }
 return x;
}
int r4(int x,int t){return x?1+(x-1+t)%3:0;}
vector<Perm> generators(int g){
 vector<Perm> res;
 if(g<5){
   // H = ker [two rows over F_3]
   string types[]={"00001","00011","00012","00112","00123"};
   int M[]={1,0,1,1}, B[]={0,1,1,2};
   for(int t=1;t<243;t++){
     int a=0,b=0,c=t,h[5];
     for(int i=0;i<5;i++){
       int j=types[g][i]-'0';
       h[i]=c%3;c/=3;a+=h[i]*M[j];b+=h[i]*B[j];
     }
     if(a%3||b%3) continue;
     Perm P;
     for(int x=0;x<N;x++){
       int y=x&1024;
       for(int i=0;i<5;i++)y|=r4((x>>(i*2))&3,h[i])<<(i*2);
       P[x]=y;
     }
     res.push_back(P);
   }
 }else{
   Perm P;
   for(int x=0;x<N;x++){
     if(g<=8){ // C21 on F64 + F8 + F4
       P[x]=mul(x&63,3,67,6)|(mul((x>>6)&7,(g&1)?1:6,11,3)<<6)|(r4(x>>9,g>=7)<<9);
     }else if(g<=12){ // C15 on F16 + F16 + F4 + F2
       P[x]=mul(x&15,1,19,4)|(mul((x>>4)&15,(g&1)?1:7,19,4)<<4)|(r4((x>>8)&3,g>=11)<<8)|(x&1024);
     }else if(g<=15){ // C9 on F64 + F4 + F4 + F2
       P[x]=mul(x&63,7,67,6)|(r4((x>>6)&3,g>=14)<<6)|(r4((x>>8)&3,g>=15)<<8)|(x&1024);
     }else abort();
   }
   res.push_back(P);
 }
 return res;
}
Perm classes(vector<Perm> maps){
 Perm o{}, q;
 int n=0;o.fill(-1);
 for(int i=0;i<N;i++) if(o[i]==-1){
   int end=1;q[0]=i;o[i]=n;
   for(int j=0;j<end;j++)for(auto &m:maps){
     int y=m[q[j]];
     if(o[y]==-1){o[y]=n;q[end++]=y;}
   }
   n++;
 }
 return o;
}
uint64_t state;
uint32_t rnd(){state^=state>>12;state^=state<<25;state^=state>>27;return (state*2685821657736338717ULL)>>32;}
int pick(int n){return uint64_t(rnd())*n>>32;}
template<int S>void search(int mode,int rounds,int steps){
 using Row=array<int16_t,S>;
 alignas(64) Row matrix[S+1]{},w,temp;
 int sgn[S+1]{};
 auto gen=generators(mode);
 Perm idx=classes(gen);
 for(auto &p:gen){
    Perm dual{};
    for(int u=0;u<N;u++)for(int b=1;b<N;b*=2)if(__builtin_parity(p[b]&u))dual[u]^=b;
    p=dual;
 }
 Perm didx=classes(gen);
 int m=1+*max_element(idx.begin(),idx.end());
 assert(m<=S&&*max_element(didx.begin(),didx.end())==m-1);
 for(int u=0;u<N;u++){
    Row counts{};
    for(int x=0;x<N;x++)counts[idx[x]]+=1-2*__builtin_parity(x&u);
    for(int j=0;j<m;j++){
      auto& a=matrix[j][didx[u]];assert(!a||counts[j]==a);a=counts[j];
    }
 }
 int peak=2049,rec=1e9;
 Row best{};
 state=12591236+mode;
 for(int trial=0;trial<rounds;trial++){
   w.fill(0);
   for(int j=0;j<m;j++){
     sgn[j]=pick(2)*2-1;
     for(int i=0;i<m;i++) w[i]+=sgn[j]*matrix[j][i];
   }
   int cur=1e9;
   int cap=40+pick(8)*2;
   double temp0=400+pick(1600), cooling=exp(log((3+pick(40))/temp0)/steps);
   for(int k=0;k<steps;k++){
     int a=pick(m),b=pick(m);
     if (a==b||pick(2)) b=S;
     int ca=-2*sgn[a],cb=-2*sgn[b],score=0;
     int16_t p=0;
     for(int i=0;i<S;i++){
        temp[i]=w[i]+ca*matrix[a][i]+cb*matrix[b][i];
        int16_t z=abs(temp[i]);
        p=max(p,z);
        int16_t d=max(0,z-cap);score+=d*d;
     }
     if(p<=peak){
       int metric=0;
       for(int i=0;i<m;i++){int d=max(0,abs(temp[i])-52);metric+=d*d;}
       if(p<peak||metric<rec){
         peak=p;rec=metric;
         for(int i=0;i<m;i++)best[i]=(i==a||i==b)?-sgn[i]:sgn[i];
       }
     }
     temp0*=cooling;
     if(score<=cur||(score-cur<23*temp0&&exp((cur-score)/temp0)*4294967296.0>rnd())){
       cur=score;sgn[a]*=-1;sgn[b]*=-1;w=temp;
     }
   }
 }
 int p=0;
 for(int u=0;u<N;u++){
   int v=0;for(int x=0;x<N;x++)v+=best[idx[x]]*(1-2*__builtin_parity(x&u));
   p=max(p,abs(v));
 }
 assert(p==peak);
 cout<<mode<<" "<<m<<" "<<1LL*rounds*steps<<" "<<p<<" "<<rec<<" ";
 for(int j=0;j<m;j++) cout<<(best[j]<0);
 cout<<endl;
}
int main(int argc,char**argv){
 if(argc<3) return 1;
 for(int mode=0;mode<=15;mode++){
   auto o=classes(generators(mode));
   int n=1+*max_element(o.begin(),o.end());
   if(n<=96)search<96>(mode,atoi(argv[1]),atoi(argv[2]));
   else if(n<=160)search<160>(mode,atoi(argv[1]),atoi(argv[2]));
   else if(n<=256)search<256>(mode,atoi(argv[1]),atoi(argv[2]));
   else search<416>(mode,atoi(argv[1]),atoi(argv[2]));
 }
}
