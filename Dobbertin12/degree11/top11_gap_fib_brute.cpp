// Sections in the coset of a small section (top11_gap.md, the cell (4,1)).  Method 2, by brute force over all
// quadratic parts modulo the pair product y0y1 (27 bits), independent of level8_scan.cpp.  Input as for
// top11_gap_fib.cpp.  Prints, for each line and level, the number of pairs (quadratic part, affine correction)
// giving a section of each weight <= 20.  About 4.5 minutes per input line.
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
int main(){
 int h,e,n;
 int line=0;
 while(cin>>h>>e>>n){
  line++;
  int V[256];
  for(int i=0;i<256;i++)V[i]=C(i);
  for(int k=0;k<n;k++){int v;cin>>v;for(int i=0;i<256;i++)V[i]^=(i&v)==v;}
  // quadratic monomials y_i y_j, i<j, except (0,1)
  vector<pair<int,int>> mon;
  for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)if(!(i==0&&j==1))mon.push_back({i,j});
  assert(mon.size()==27);
  static i16 flip[27][256];
  for(int k=0;k<27;k++)for(int y=0;y<256;y++)flip[k][y]=((y>>mon[k].first)&(y>>mon[k].second)&1)?-1:1;
  i16 sg[256],a0[256],a1[256];
  i16 lev0[256],lev1[256];
  for(int y=0;y<256;y++){sg[y]=1-2*V[y];lev0[y]=Q(y)==0;lev1[y]=Q(y)==1;}
  long cnt[2][32]={};
  long long gray=0;
  for(long long it=0;it<(1LL<<27);it++){
   if(it){int k=__builtin_ctzll(it);for(int y=0;y<256;y++)sg[y]*=flip[k][y];}
   for(int y=0;y<256;y++){a0[y]=sg[y]*lev0[y];a1[y]=sg[y]*lev1[y];}
   fwt(a0);fwt(a1);
   for(int b=0;b<256;b++){
    int w0=(136-abs(a0[b]))/2, w1=(120-abs(a1[b]))/2;
    if(w0<=20)cnt[0][w0]++;
    if(w1<=20)cnt[1][w1]++;
   }
  }
  for(int t=0;t<2;t++){
   cout<<"line "<<line<<" h "<<h<<" e "<<e<<" level "<<t<<" sections of weight <=20:";
   for(int w=0;w<=20;w++)if(cnt[t][w])cout<<" "<<w<<"@"<<cnt[t][w];
   cout<<endl;
  }
 }
}
