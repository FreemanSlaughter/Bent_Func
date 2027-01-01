#include <bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
int A[64],Q[64];
vector<int>labels;
int bit(int y,int h){return dot(y,h)^(h>>6);}
int main(){
 for(int e=0;e<16;e++)if(__builtin_popcount(e)==1||__builtin_popcount(e)==2)labels.push_back(e);
 for(int y=0;y<64;y++){int k=__builtin_popcount(y);A[y]=k==0||k>=5;Q[y]=(k+1)/2%2;}
 for(int g:{0,1,2}){
   int mn=100000,fix=0;
   for(int v=0;v<64;v++){
    if(!g&&v!=0&&v!=1&&v!=3&&v!=7)continue;
    Vec X{},G{};
    for(int e:labels)for(int y=0;y<64;y++)if(!Q[y]){
     int u=!g?0:g==1?dot(y,1)*dot(y,2):dot(y,3)*dot(y,5);
     X[e*64+y]=1-2*(A[y]^u^((e&1)*dot(v,y)));
     G[e*64+y]=36;
    }
    int cnt=0;
    for(int k=0;k<1024;k++){
      bool ok=true;
      for(int i=1;i<32;i++){
       int x=0;for(int j=0;j<10;j++)x|=dot(labels[j]|16,i)<<j;
       if((k^x)<k)ok=false;
      }
      if(!ok)continue;
      auto w=X;cnt++;
      for(int j=0;j<10;j++)if(k>>j&1)for(int y=0;y<64;y++)w[64*labels[j]+y]*=-1;
      mn=min(mn,dual(w,G,0,6500));
    }
    assert(cnt==32);if(!v)fix=mn;
   }
   cout<<"Odd raw "<<g<<" fixed "<<fix<<" all "<<mn<<endl;
   assert(fix>=6500&&mn>=(g?6500:4600));
 }
 // Four-flat directions and circuit label assignments up to permutations,
 // and simultaneous translation of the two affine bits.
 map<array<int,4>,pair<int,int>> m;
 for(int x=0;x<16;x++)for(int y=0;y<16;y++){
   array<int,4>a={};
   for(int e:{0,7,11,13,14,15})a[dot(x,e)+dot(y,e)*2]++;
   for(int k=1;k<4;k++){auto b=a;for(int t=0;t<4;t++)b[t]=a[t^k];a=min(a,b);}
   m[a]={x,y};
 }
 int count=0,mnd=100000;
 for(int a=1;a<64;a++)for(int b=a+1;b<64;b++)if((a^b)>b){
  count++;
  int words[4][64]={},F[128][64]={},K[128][64]={};
  int low=40;
  for(int j=0;j<4;j++)for(int y=0;y<64;y++)
      words[j][y]=(dot(y,a)^(j&1))*(dot(y,b)^(j>>1));
  for(int h=0;h<128;h++){
    int w=0;
    for(int y=0;y<64;y++){
      F[h][y]=(1-Q[y])*(A[y]^bit(y,h));
      K[h][y]=(1-Q[y])*(A[y]^bit(y,h)^words[0][y]);
      w+=K[h][y];
    }
    low=min(w,low);
  }
  assert(low>=5);
  for(int j=0;j<4;j++)for(int h=0;h<128;h++){
    int d=0,v=0,w=0,u=0,kw=0;
    for(int y=0;y<64;y++){
      int t=words[j][y];
      d+=t*(A[y]^Q[y]^bit(y,h));
      v+=F[h][y]*(7-6*t);w+=F[h][y];
      u+=K[h][y]*(7-6*t);kw+=K[h][y];
    }
    assert(d>=1);
    if(w!=1)assert(v>=45);
    if(low==5&&kw!=5)assert(u>=17);
  }
  for(auto [h,v]:m){
    auto [x,z]=v;
    Vec V{};
    for(int e:{0,7,11,13,14,15})for(int y=0;y<64;y++)if(Q[y]){
      int u=(dot(y,a)^dot(z,e))*(dot(y,b)^dot(x,e));
      V[e*64+y]=1-2*(A[y]^u);
    }
    int dd=64*168-4*fw(V.data());
    mnd=min(mnd,dd);
  }
 }
 cout<<"Directions "<<count<<" assignments "<<m.size()<<" minimum Delta "<<mnd<<endl;
 assert(count==651&&m.size()==6&&mnd>1920);
}
