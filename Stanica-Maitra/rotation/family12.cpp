// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Input from last12.py. Compile with GCC -O3 -march=native -std=c++20.
#include <cstdlib>
#include <cstdio>
#include <cstdint>
#include <cassert>
#include <ctime>
#include "balance.hpp"
#include "quad12.hpp"
#include "weight3.hpp"
using U=uint32_t;
using W=uint64_t;
using Mask=__uint128_t;
int low(U v){return __builtin_ctz(v);}
int wt(Mask v){return __builtin_popcountll(v)+__builtin_popcountll(v>>64);}
int msb(U v){return 31-__builtin_clz(v);}
struct alignas(64) Coef{
 U u[32]; U q[48];
 void add(const Coef& r){
   for(int j=0;j<32;++j)u[j]^=r.u[j];
   for(int j=0;j<48;++j)q[j]^=r.q[j];
 }
} cur,first[25],second[25][25];
struct Const{U a;U b;};
Const third[25][25][25],delta[25][26];
alignas(64) U Q[32][32];
Mask e[61][19];
int nt,choices[10][19],targets[10][2],header[3],width;
U squash(W v){return U(v);}
struct Stats{
 W total,selected,ext,allowed,linear,candidates,short_hits,hits,exact,passed;
} stats;
U transforms[6][26]; int nsy;
void init(){
  assert(scanf("%d%d%d%d",header,header+1,header+2,&nt)==4);
  assert(nt<=10);
  for(int i=0;i<nt;i++){
    assert(scanf("%d%d",targets[i],targets[i]+1)==2);
    for(int &x:choices[i])assert(scanf("%d",&x)==1);
  }
  for(auto &r:e)for(auto &x:r){
    W a,b;assert(scanf("%lu%lu",&a,&b)==2); x=(Mask(b)<<64)|a;
  }
  weight3::custom_init(e);balance::init(e);
  int m;assert(scanf("%d",&m)==1);
  while(m--){
    W k,u,v;assert(scanf("%lu%lu%lu",&k,&u,&v)==3);
    u=squash(u);if(u)width=std::max(width,32-__builtin_clz(U(u)));
    U a=k%33554432; W b=k>>25;
    int i[3],n=0;
    for(;a;a&=a-1)i[n++]=low(a);
    if(b&(b-1)){
      assert(!u&&!n&&!(b>>30)&&__builtin_popcountll(b)==2);
      int j=low(b),h=msb(b);
      Q[j][h]=Q[h][j]=v;
    }else if(n==3){
      assert(!b);third[i[0]][i[1]][i[2]]={U(u),U(v)};
    }else{
      auto &t=n==0?cur:n==1?first[i[0]]:second[i[0]][i[1]];
      int j=b?__builtin_ctzll(b):35;
      t.q[j]=v;
      if(j<30)t.u[j]=u;
      else if(j==35)t.u[30]=u;
      else assert(!u);
    }
  }
  // At the first toggle of bit i only bit i-1 is already on, for i>0.
  for(int i=0;i<25;i++){
    if(i)first[i].add(second[i-1][i]);
    for(int j=i+1;j<25;j++){
      Const d={0,0};
      if(i)d=third[i-1][i][j];
      if(j>i+1){
        d.a^=third[i][j-1][j].a;
        d.b^=third[i][j-1][j].b;
      }
      delta[i][j]=d;
    }
  }
  if(scanf("%d",&nsy)==1){
    assert(nsy>=0&&nsy<=5);
    for(int i=0;i<nsy;i++)for(auto &x:transforms[i])assert(scanf("%u",&x)==1);
  }
}
void advance(U x){
  int i=low(x);x&=x-1;
  if(x){
    int j=low(x);x&=x-1;
    auto &d=delta[i][j];
    if(x){auto t=third[i][j][low(x)];d.a^=t.a;d.b^=t.b;}
    first[i].add(second[i][j]);
    first[i].u[30]^=d.a; first[i].q[35]^=d.b;
  }
  cur.add(first[i]);
  weight3::step(i);
  for(int j=0;j<19;j++)e[0][j]^=e[i+1][j];
  for(int j=0;j<nsy;j++)transforms[j][25]^=transforms[j][i];
}
U outer,offset,sol[32],pv[5],pm[5],R[32][32],nsol;
int np;
U reduce(U a){
 for(int j=0;j<np;j++)a^=(-!!(a&pm[j]))&pv[j];
 return a;
}
U value(U v){
 U x=cur.q[35];
 for(;v;v&=v-1){
   int j=low(v); x^=cur.q[j];
   for(U w=v&(v-1);w;w&=w-1)x^=Q[j][low(w)];
 }
 return x;
}
// Test selected necessary magnitudes directly on the input rows.
void test(U b,U c){
 stats.hits++;
 W x=outer|(W(b)<<25)|(W(c)<<55);
 int sum=0;
 for(int j=0;j<19;j++){
   Mask z=e[0][j];
   W y=(x>>25)<<25;
   for(;y;y&=y-1)z^=e[1+__builtin_ctzll(y)][j];
   int m=128-2*wt(z);
   if(j==18 ? abs(m)!=40 : (abs(m)>24 || m%8))return;
   sum+=(j==18?1:7)*m;
 }
 stats.exact++;
 if(abs(sum)!=128)return;
 stats.passed++;
 printf("candidate %lu\n",x);
}
void check(U s){
 stats.short_hits++;
 U b=offset;
 for(;s;s&=s-1)b^=sol[low(s)];
 U q=value(b);
 if(reduce(q))return;
 for(U c=0;c<32;c++){
    U v=q;
    for(U a=c;a;a&=a-1)v^=cur.q[30+low(a)];
    if(!v)test(b,c);
 }
}
#include "linear48.hpp"
#include "matrix48.hpp"
speed48::Matrix mat;
void prepare(){ mat.init(Q); }
__m512i vreduce(__m512i v) {
  for(int j=0;j<np;j++)v=_mm512_mask_xor_epi32(v,_mm512_test_epi32_mask(v,_mm512_set1_epi32(pm[j])),v,_mm512_set1_epi32(pv[j]));
  return v;
}
void search(){
 np=0;
 for(int i=0;i<5;i++){
   U v=reduce(cur.q[30+i]);
   if(v){pv[np]=v;pm[np++]=1U<<msb(v);}
 }
 int n=nsol;
 stats.candidates+=W(1)<<n;
 if(n<9){
   for(U i=0;i<(1U<<n);i++)check(i);
   return;
 }
 sol[n]=offset;
 U z=reduce(mat.apply(sol,n+1,cur.q,cur.q[35],R,vreduce));
 speed48::solve<4>(n,z,R[31],R,check);
}
int main(int argc,char**argv){
 init();prepare();
 U bound=argc>1?atoi(argv[1]):(1U<<25);
 assert(bound<=(1U<<25));
 for(U i=0;i<bound;i++){
   if(i)advance(i);
   outer=i^(i>>1);
   stats.total++;
   bool keep=true;
   for(int j=0;j<nsy;j++)if(transforms[j][25]<outer)keep=false;
   if(!keep)continue;
   stats.selected++;
   if(abs(128-2*wt(e[0][18]))!=40)continue;
   stats.ext++;
   int w1=128-2*wt(e[0][0]);
   bool measured=false;
   for(int t=0;t<nt;t++)if(w1==targets[t][0]){
     stats.allowed++;
     int m=16;
     assert(width<=16 && targets[t][1]<65536);
     alignas(64) U vals[32];
     std::copy_n(cur.u,32,vals);
     U rhs=cur.u[30]^U(targets[t][1]);
     if(!weight3::add_constraints(vals,rhs,m,choices[t]))continue;
     int n=speed48::linear(30,m,vals,rhs,sol,offset);
     if(n<0)continue;
     nsol=n;
     stats.linear++;
     if(!measured){balance::measure(e[0]);measured=true;}
     if(balance::split(offset,sol,n))search();
   }
 }
 auto v=stats;
 printf("row %d %d %d %lu %lu %lu %lu %lu %lu %lu %lu %lu %lu\n",header[0],header[1],header[2],
    v.total,v.selected,v.ext,v.allowed,v.linear,v.candidates,v.short_hits,v.hits,v.exact,v.passed);
}
