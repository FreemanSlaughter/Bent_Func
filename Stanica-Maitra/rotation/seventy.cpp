// Exhaustive subroutine for extreme.py --72, using AVX-512BW.
// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Build with g++ -std=c++20 -O3 -march=native seventy.cpp -o seventy
#include <cstdio>
#include <cassert>
#include <cstring>
#include <cstdlib>
#include <cstdint>
#include <immintrin.h>
#include <ctime>
#include <initializer_list>
using U=unsigned;
using W=unsigned long;
using Mask=__uint128_t;
int cnt(Mask x){return __builtin_popcountll(x)+__builtin_popcountll(x>>64);}
int idx(U x){return __builtin_ctz(x);}
int msb(U x){return 31-__builtin_clz(x);}
#define FORBITS(i,k) for(U i##_it=(k),i;i##_it&&((i=idx(i##_it)),true);i##_it&=i##_it-1)
Mask t[61][19],p[19];
U Q[32][32],L[36],cur;
U CA[26][36],CQ[26][26][36],CF[26][26][26], CC[26][26];
U nsol,outer; W sol[36],offset;
W gp,gw,gl,gf,gg,gchk;
// Store 32 necessary equations in one word. Their form at fixed A is
//   cur(A) + L(A).(B,C) + Q(B).
// The functions cur and L have degree at most three and two, respectively.
void init(){
  for(auto &row:t)for(auto &s:row){W a,b;assert(scanf("%lu%lu",&a,&b)==2);s=a+((Mask)b<<64);}
  memcpy(p,t[0],sizeof(p));
  int n;assert(scanf("%d",&n)==1);
  for(;n-->0;){
    W k,v;assert(scanf("%lu%lu",&k,&v)==2);v&=0xffffffffUL;
    W b=k>>25;U a=k&((1u<<25)-1);
    int i[3]={25,25,25},r=0;
    FORBITS(j,a)i[r++]=j;
    if(__builtin_popcountl(b)>=2){
      assert(!a && !(b>>30));
      int j=idx(b), h=msb(b);
      assert(h<30);
      Q[j][h]=Q[h][j]=v;
    } else if(b){
      int j=__builtin_ctzl(b);
      assert(r<=2);
      if(r==0)L[j]=v;
      if(r==1)CA[i[0]][j]=v;
      if(r==2)CQ[i[0]][i[1]][j]=v;
    } else {
      CF[i[0]][i[1]][i[2]]=v;
    }
  }
  cur=CF[25][25][25];
  for(int i=0;i<25;i++){
    for(int j=0;j<36;j++)if(i)CA[i][j]^=CQ[i-1][i][j];
    CC[i][25]=CF[i][25][25]^(i?CF[i-1][i][25]:0);
    for(int j=i+1;j<25;j++){
      CC[i][j]=CF[i][j][25]^(i?CF[i-1][i][j]:0)^(j>i+1?CF[i][j-1][j]:0);
    }
  }
}
// At step x of the binary reflected Gray code, i is the index of
// the least set bit. Between two flips of i exactly one higher bit j
// changes, the second least set bit of x. For cubics the change in the
// second difference is indexed by the third least set bit. The first
// flip at i has lower digits all zero except i-1 when i>0.
void advance(U x){
  int i=idx(x);x&=x-1;
  if(x){
    int j=idx(x);x&=x-1;
    if(x)CC[i][j]^=CF[i][j][idx(x)];
    CC[i][25]^=CC[i][j];
    for(int h=0;h<36;h++)CA[i][h]^=CQ[i][j][h];
  }
  for(int h=0;h<36;h++)L[h]^=CA[i][h];
  cur^=CC[i][25];
  for(int h=0;h<19;h++)p[h]^=t[1+i][h];
}

Mask tr[19][16]; U vn[19][35];
int zmap[]={1,3,5,7,9,11,13,15,19,21,23,27,29,31,43,47,55,63,127};
void setup(){
  for(int j:{5,6,3,8,9}){
    int size=1;
    for(int i=0;i<35;i++){
      Mask r=t[i+26][j];int k=0;
      while(k<size&&tr[j][k]!=r)k++;
      if(k==size){
        assert(size<16);
        for(int l=0;l<size;l++)tr[j][l+size]=tr[j][l]^r;
        size*=2;
      }
      vn[j][i]=k;
    }
    assert(size==16);
  }
}
bool solve(int a){
  W rhs=0,vals[35]={};int neq=19;
  // On each weight-three slice the possible affine changes span only
  // four dimensions. Test all sixteen, imposing every affine equation
  // on their coordinates that holds for all acceptable changes.
  for(int j:{5,6,3,8,9}){
    U ok=0;
    for(int k=0;k<16;k++)
      if(128-2*cnt(p[j]^tr[j][k])==((j==5||j==6)?-3*a:a))ok|=1U<<k;
    if(!ok)return false;
    int b=idx(ok);
    U dep=1;
    for(int h=1;h<16;h++)if(!(dep>>h&1)){
      bool valid=true;
      FORBITS(k,ok)if(__builtin_parity((k^b)&h)){valid=false;break;}
      if(!valid)continue;
      FORBITS(i,dep)dep|=1U<<(i^h);
      rhs|=W(__builtin_parity(b&h))<<neq;
      for(int i=0;i<35;i++)vals[i]|=W(__builtin_parity(vn[j][i]&h))<<neq;
      neq++;
    }
  }
  for(int j=1;j<19;j++){
    if(__builtin_popcount(zmap[j])==3)continue;
    int w=cnt(p[j]);
    int target=(__builtin_parity(zmap[j])?a:0);
    if((128-2*w-target)%16!=0)return false;
    rhs|=W(((128-2*w-target)>>4)&1)<<j;
    for(int i=0;i<35;i++)
      vals[i]|=W(((cnt(p[j]^t[i+26][j])-w)>>3)&1)<<j;
  }
  W vec[44]={},tag[44];
  nsol=0;
  for(int i=0;i<35;i++){
    W x=vals[i],b=1UL<<i;
    while(x){
      int j=__builtin_ctzl(x);
      if(!vec[j]){vec[j]=x;tag[j]=b;break;}
      x^=vec[j];b^=tag[j];
    }
    if(!x)sol[nsol++]=b;
  }
  offset=0;
  while(rhs){
    int j=__builtin_ctzl(rhs);
    if(!vec[j])return false;
    offset^=tag[j];rhs^=vec[j];
  }
  return true;
}
alignas(64) U R[32][32];
U value(W x){
  U b=x&((1U<<30)-1);
  U v=cur;
  FORBITS(i,x>>30)v^=L[30+i];
  FORBITS(i,b){
    v^=L[i];
    FORBITS(j,i_it&(i_it-1))v^=Q[i][j];
  }
  return v;
}
void check(U s){
  gg++;
  W b=offset;
  FORBITS(i,s)b^=sol[i];
  if(value(b))return;
  gchk++;
  printf("survivor %u %u %u\n",outer,U(b&((1U<<30)-1)),U(b>>30));
}
void search(){

  int n=nsol;
  assert(n<=30);
  if(n<5){for(int i=0;i<(1<<n);i++)check(i);return;}
  gf+=W(1)<<n;
  // Pull the quadratic system back along the affine parametrization
  // returned by solve. R[j][k] is the polarized quadratic coefficient.
  for(int j=0;j<n;j++){
    W a=sol[j];
    U q[32]={};
    FORBITS(i,a&((1U<<30)-1))for(int l=0;l<32;l++)q[l]^=Q[i][l];
    for(int k=0;k<j;k++){
      U r=0;
      FORBITS(i,sol[k])r^=q[i];
      R[j][k]=R[k][j]=r;
    }
    U r=0; FORBITS(i,offset)r^=q[i];
    R[31][j]=value(a)^cur^r;
  }
  U z=value(offset);
  // Handle the first five free bits in parallel in the 32 SIMD lanes.
  // Gray-code the remaining bits and test the low 16 equations first.
  __m512i c=_mm512_set1_epi16(z),ds[32];
  alignas(64) unsigned short t0[5][32];
  for(int k=0;k<5;k++)for(int i=0;i<32;i++)t0[k][i]=-((i>>k)&1);
  for(int j=0;j<n;j++){
    __m512i r=_mm512_set1_epi16(R[31][j]^(j>5?R[j][j-1]:0));
    for(int k=0;k<5&&k<j;k++)r^=_mm512_set1_epi16(R[j][k])&_mm512_load_si512(t0[k]);
    if(j<5)c^=r&_mm512_load_si512(t0[j]);
    else ds[j]=r;
  }
  for(U k=1;;k++){
    U a=_mm512_cmpeq_epi16_mask(c,_mm512_setzero_si512());
    if(__builtin_expect(a!=0,0)){
      U base=((k-1)^((k-1)>>1))<<5;
      FORBITS(i,a)check(base+i);
    }
    if(k==(1U<<(n-5)))break;
    U i=idx(k)+5,s=k&(k-1);
    if(s)ds[i]^=_mm512_set1_epi16(R[i][5+idx(s)]);
    c^=ds[i];
  }
}
int main(){
  int h[3];
  assert(scanf("%d%d%d",h,h+1,h+2)==3);
  init();setup();
  U bound=1U<<25;
  for(U i=0;i<bound;i++){
    outer=i^(i>>1);
    if(i)advance(i);
    if(abs(128-2*cnt(p[18]))!=72)continue;
    gp++;
    int a=128-2*cnt(p[0]);if(abs(a)!=8)continue;
    gw++;
    if(!solve(a))continue;
    gl++;
    search();
  }
  printf("H %d %d %d gp %lu gw %lu gl %lu gf %lu gg %lu gchk %lu time %.3f\n",h[0],h[1],h[2],gp,gw,gl,gf,gg,gchk,clock()*1./CLOCKS_PER_SEC);
}
