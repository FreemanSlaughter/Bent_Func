// The two small rectangles in the constant-matrix argument.
#include <cstdio>
#include <cassert>
#include <cstdlib>
#include <vector>
#include <algorithm>
using namespace std;
int Q(int x){return __builtin_parity(x&(x>>1)&5);}
int P(int x){return __builtin_parity(x);}
int main(){
 for(int t=0;t<2;t++){
  vector<int>A,B;
  for(int x=0;x<16;x++){
   if(Q(x))A.push_back(x);
   if(t ? !Q(x) : x%4!=3 && x/4!=3) B.push_back(x);
  }
  vector<int> decomp;
  for(int i=0;i<65536;i++){
   int mask=0;
   for(int x:B) if(i>>x&1)mask|=1<<x;
   if(mask!=i)continue;
   bool keep=true;
   for(int y=0;y<32;y++){
    int v=0;
    for(int x:B) if(P(x&y)^((y>>4)&1))v|=1<<x;
    if((mask^v)<mask){keep=false;break;}
   }
   if(keep)decomp.push_back(i);
  }
  assert(decomp.size()==(t?32:16));
  int best=0;
  for(int i:{0,1<<A[0]}){
   int wt[16]={};
   for(int x=0;x<16;x++)for(int y:A)wt[x]+=1-2*(P(x&y)^(i>>y&1));
   for(int code=0;code<65536;code++){
    int D[16]={};
    for(int x:B)for(int j=0;j<4;j++)if(x>>j&1)D[x]^=(code>>(4*j))&15;
    for(int j:decomp) {
     int total=0;
     for(int x=0;x<16;x++){
      int v[16]={};
      for(int y:B)v[y]=(1-2*((j>>y)&1))*wt[x^D[y]];
      for(int m=1;m<16;m*=2)for(int k=0;k<16;k++)if(!(k&m)){
       int l=v[k];v[k]+=v[k|m];v[k|m]=l-v[k|m];
      }
      for(int k:v)total+=abs(k);
     }
     best=max(total,best);
    }
   }
  }
  assert(best==(t?1680:1584));
  printf("6 x %zu rectangle, maximum Walsh absolute sum %d\n",B.size(),best);
 }
}
