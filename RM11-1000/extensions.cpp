// Build with g++ -O3 -std=c++20 -march=native extensions.cpp -o extensions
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
// Coordinates are always in ascending bit order.
int sq(int x,int n,int poly){
 int ans=0;
 for(int i=0;i<n;i++) if((x>>i)&1)ans^=mul(1,2*i,poly,n);
 return ans;
}
vector<Perm> generators(int g){
 vector<Perm> res;
 auto add=[&](auto f){
   Perm p;
   for(int x=0;x<N;x++)p[x]=f(x);
   res.push_back(p);
 };
 if(g<=11){
   // Two identical irreducible C5 blocks and three fixed bits.
   add([](int x){return mul(x&15,3,19,4)+16*mul(x>>4&15,3,19,4)+(x&1792);});
   if(g<6){
     // Frob or square of Frob, also a unitriangular operator.
     add([&](int x){
       int a=x&15,b=x>>4&15,c=x>>8;
       for(int k=0;k<1+(g>=3);k++) {a=sq(a,4,19);b=sq(b,4,19);}
       if(g%3==1)c^=(c&1)<<1;
       if(g%3==2)c^=(c&3)<<1;
       return a+16*b+256*c;
     });
   }else if(g<9){
     // Involution mixing copies.
     add([&](int x){
       int a=x&15,b=x>>4&15,c=x>>8;
       if(g==7)c^=(c&1)<<1;
       if(g==8)c^=(c&3)<<1;
       return (a^b)+16*b+256*c;
     });
   }else{
     // Extra order three on one moving summand and two fixed bits.
     add([](int x){return mul(x&15,5,19,4)+(x&240)+256*r4(x>>8&3,1)+(x&1024);});
     if(g>9)add([&](int x){
       int a=x&15,b=x>>4&15,c=x>>8;
       for(int k=0;k<1+(g==11);k++){
         a=sq(a,4,19);b=sq(b,4,19);c=sq(c&3,2,7)+(c&4);
       }
       return a+16*b+256*c;
     });
   }
 }else if(g<20){
   g-=12;
   // C7 times C3, optionally extended by the Frobenius of F8.
   add([&](int x){return mul(x&7,1,11,3)+8*mul(x>>3&7,1,11,3)+64*mul(x>>6&7,(g&1)?6:1,11,3)+(x&1536);});
   add([&](int x){
     int a=x&7,b=x>>3&7;
     return b+8*(a^b)+(x&448)+512*r4(x>>9,(g>>1)&1);
   });
   if(g&4)add([](int x){return sq(x&7,3,11)+8*sq(x>>3&7,3,11)+64*sq(x>>6&7,3,11)+(x&1536);});
 }else{
   assert(g==20);
   add([](int x){return ((x<<1)&2047)+(x>>10);});
   add([](int x){int z=0; for(int i=0;i<11;i++)z|=((x>>i)&1)<<(10-i); return z;});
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
 state=58723943+mode;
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
         if(p<peak && p<=54)
           cerr<<"mode "<<mode<<" first peak "<<p<<" trial "<<trial<<" proposal "<<k<<" threshold "<<cap<<endl;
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
 int first=argc>3 ? atoi(argv[3]):0,last=argc>3?first:20;
 for(int mode=first;mode<=last;mode++){
   auto o=classes(generators(mode));
   int n=1+*max_element(o.begin(),o.end());
   if(n<=96)search<96>(mode,atoi(argv[1]),atoi(argv[2]));
   else if(n<=160)search<160>(mode,atoi(argv[1]),atoi(argv[2]));
   else if(n<=256)search<256>(mode,atoi(argv[1]),atoi(argv[2]));
   else search<416>(mode,atoi(argv[1]),atoi(argv[2]));
 }
}
