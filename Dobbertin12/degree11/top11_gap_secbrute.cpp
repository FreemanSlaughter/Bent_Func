// Sections in the coset of each small section (top11_gap.md, the refined split of the cell (4,1)).  Method 2, by
// brute force over all 2^27 quadratic parts modulo Q (the coefficient of y0y1 is zero), independent of
// level8_scan.cpp.  Input and output as for top11_gap_secscan.cpp.  Argument: the weight cap (at most 30).
// About four and a half minutes per input line.
#include <bits/stdc++.h>
using namespace std;
static inline int Q(int x){return __builtin_parity(x&(x>>1)&85);}
static inline int C(int x){return __builtin_popcount(x&(x>>1)&85)>>1&1;}
typedef int16_t i16;
static inline void fwt(i16* a){
 for(int k=1;k<256;k*=2)for(int i=0;i<256;i+=2*k)for(int j=i;j<i+k;j++){
  i16 t=a[j];a[j]=t+a[j+k];a[j+k]=t-a[j+k];
 }
}
int main(int argc,char**argv){
 assert(argc==2);
 int capw=atoi(argv[1]);
 assert(capw<=30);
 int PI[8][8];{int k=0;for(int a=0;a<8;a++)for(int b=a+1;b<8;b++)PI[a][b]=k++;}
 int h,e,n;
 int line=0;
 while(cin>>h>>e>>n){
  line++;
  int V[256];
  for(int i=0;i<256;i++)V[i]=C(i);
  for(int k=0;k<n;k++){int v;cin>>v;for(int i=0;i<256;i++)V[i]^=(i&v)==v;}
  vector<pair<int,int>> mon;
  for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)if(!(i==0&&j==1))mon.push_back({i,j});
  assert(mon.size()==27);
  static i16 flip[27][256];
  for(int k=0;k<27;k++)for(int y=0;y<256;y++)flip[k][y]=((y>>mon[k].first)&(y>>mon[k].second)&1)?-1:1;
  i16 sg[256],a0[256],a1[256],lev0[256],lev1[256];
  for(int y=0;y<256;y++){sg[y]=1-2*V[y];lev0[y]=Q(y)==0;lev1[y]=Q(y)==1;}
  vector<array<long,4>> out[2];
  long gray=0;
  for(long it=0;it<(1L<<27);it++){
   if(it){int k=__builtin_ctzl(it);gray^=1L<<k;for(int y=0;y<256;y++)sg[y]*=flip[k][y];}
   for(int y=0;y<256;y++){a0[y]=sg[y]*lev0[y];a1[y]=sg[y]*lev1[y];}
   fwt(a0);fwt(a1);
   for(int b=0;b<256;b++){
    int w0=(136-abs(a0[b]))/2, w1=(120-abs(a1[b]))/2;
    if(w0<=capw||w1<=capw){
     long q=0;for(int k=0;k<27;k++)if(gray>>k&1)q|=1L<<PI[mon[k].first][mon[k].second];
     if(w0<=capw)out[0].push_back({w0,q,b,0});
     if(w1<=capw)out[1].push_back({w1,q,b,0});
    }
   }
  }
  for(int t=0;t<2;t++){
   for(auto&r:out[t])printf("sec %d %d %ld %lx %ld\n",line,t,r[0],r[1],r[2]);
   printf("total %d %d %zu\n",line,t,out[t].size());
  }
 }
}
