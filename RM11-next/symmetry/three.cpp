#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <set>
using namespace std;
using Row=array<int,32>;
using Perm=array<int,32>;
vector<int> H,L;
vector<Perm> P;
int G[32][32];
vector<pair<int,Row>> valid;
void init(){
 for(int i=0;i<32;i++){
   if(__builtin_popcount(i)==3||__builtin_popcount(i)==4) H.push_back(i);
   else if(i!=31)L.push_back(i);
   for(int j=0;j<32;j++){
     int x=1;
     for(int k=0;k<5;k++)if(i>>k&1)x*=(j>>k&1)?-1:3;
     G[i][j]=x;
   }
 }
 Perm v={0,1,2,3,4};
 do{
  Perm p{};
  for(int i=0;i<32;i++)for(int j=0;j<5;j++)if(i>>j&1)p[i]|=1<<v[j];
  P.push_back(p);
 }while(next_permutation(v.begin(),v.begin()+5));
}
int main(){
 init();
 vector<Row> rows;
 for(int i=0;i<65536;i++){
   Row v{};
   for(int j=0;j<16;j++)for(int k=0;k<32;k++)v[k]+=(i>>j&1)?-G[L[j]][k]:G[L[j]][k];
   rows.push_back(v);
 }
 set<int> seen;
 int models=0;
 for(int i=0;i<32768;i++){
   if(seen.count(i))continue;
   models++;
   for(auto&p:P){
     int img=0;
     for(int j=0;j<15;j++)if(i>>j&1) img|=1<<(find(H.begin(),H.end(),p[H[j]])-H.begin());
     seen.insert(img);
   }
   for(int c:{1,3}){
    Row v{};
    for(int j=0;j<15;j++)for(int k=0;k<32;k++)v[k]+=(i>>j&1)?-G[H[j]][k]:G[H[j]][k];
    for(int k=0;k<31;k++) v[k]+=c*G[31][k]/3;
    for(int t=0;t<65536;t++){
      auto&r=rows[t];
      int k=0;
      for(;k<31;k++)if(abs(v[k]+r[k])>62)break;
      if(k!=31)continue;
      Row a{};
      for(int k=0;k<31;k++) a[k]=v[k]+r[k];
      a[31]=v[31]+r[31];
      if(c==1) {if(abs(a[31]+21)>62||abs(a[31]-43)>62)continue;}
      else if(abs(a[31]-1)>62)continue;
      valid.push_back({c,a});
    }
   }
 }
 printf("models %d layers %zu\n",models,valid.size());
 int compatible=0;
 for(auto&[c,x]:valid)for(auto&[d,y]:valid){
   if(abs(x[0])+abs(y[0])>62)continue;
   int t=c==1?21:-1,u=d==1?21:-1;
   if(abs(x[31]+t)+abs(y[31]+u)>62)continue;
   bool a=true,b=true;
   if(abs(x[31]+(c==1?-43:-1))+abs(y[31]+(d==1?-43:-1))>62)a=false;
   if(abs(x[31]+t)+abs(y[31]+(d==1?-43:-1))>62||abs(x[31]+(c==1?-43:-1))+abs(y[31]+u)>62)b=false;
   if(!a&&!b)continue;
   for(auto&p:P){
    int k=1;
    for(;k<31;k++)if(abs(x[k])+abs(y[p[k]])>62)break;
    if(k==31){ compatible++;break;}
   }
 }
 printf("compatible %d\n",compatible);
 assert(models==544 && valid.size()==4260 && compatible==0);
}
