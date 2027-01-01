// Quadratic orbits and section moment bounds. See cells532.md.
#include <bits/stdc++.h>
using namespace std;

int wt(int x){return __builtin_popcount(x);}
int id(int i,int j){return i*(i-1)/2+j;} // i>j
int edge(int g,int i,int j){return g>>id(max(i,j),min(i,j))&1;}

// Smallest adjacency mask among orders with nondecreasing degree.
int canon(int a,int n){
  int d[8]={};
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(edge(a,i,j)){d[i]++;d[j]++;}
  int s[8];
  copy(d,d+n,s);
  sort(s,s+n);
  int v[8],best=INT_MAX;
  auto visit=[&](auto&& visit,int i,int used,int g)->void{
    if(g>=best)return;
    if(i==n){best=g;return;}
    for(int b=0;b<n;b++)if(!(used>>b&1)&&s[i]==d[b]){
      int h=g;
      for(int j=0;j<i;j++)h|=edge(a,b,v[j])<<id(i,j);
      v[i]=b;
      visit(visit,i+1,used|(1<<b),h);
    }
  };
  visit(visit,0,0,0);
  return best;
}

set<int> graphs(){
  set<int> reps={0};
  for(int n=2;n<=8;n++){
    set<int> next;
    for(int b:reps)for(int c=0;c<1<<(n-1);c++)
      next.insert(canon(b|(c<<id(n-1,0)),n));
    swap(reps,next);
  }
  assert(reps.size()==12346);
  return reps;
}

using b=bitset<256>;
using U=uint64_t;
int push(int x,int i,int j){
 int a=x|(__builtin_parity(x)<<8);
 if(((a>>i)^(a>>j))&1)a^=(1<<i)^(1<<j);
 if((a&512))a^=1023;
 return a&255;
}
int bil(int g,int x,int y){
 int t=0;
 for(int i=1;i<8;i++)t^=__builtin_parity((g>>id(i,0))&((1<<i)-1)&(((x>>i&1)*y)^((y>>i&1)*x)));
 return t;
}
vector<vector<int>>orbs;
void setup(int spots=10){
 auto gr=graphs();
 while(!gr.empty()){
   vector<int> V={*gr.begin()};gr.erase(gr.begin());
   for(int i=0;i<int(V.size());i++)for(int s=7;s<spots-1;s++){
     for(int a=0;a<=s;a++){
      int g=V[i],mask=0;
      int p[8];
      for(int k=0;k<8;k++)p[k]=push(1<<k,a,s+1);
      for(int x=1;x<8;x++)for(int y=0;y<x;y++)mask|=bil(g,p[x],p[y])<<id(x,y);
      int idcode=canon(mask,8);
      if(gr.erase(idcode))V.push_back(idcode);
     }
   }
   orbs.push_back(V);
 }
 assert((spots==10 && orbs.size()==436)||(spots==9 && orbs.size()==2038));
}
b A,Q,X[256],Y[256],unit(1);
int ll[37],o;
void init(){
 for(int i=0;i<256;i++){
  int k=wt(i);A[i]=k<=2||k>=7;Q[i]=k/2%2;
  if(k<=2)ll[o++]=i;
  for(int j=0;j<256;j++){X[i][j]=(i&j)==i;Y[i][j]=__builtin_parity(i&j);}
 }
}
b moment(b a){for(int i=1;i<256;i*=2)a^=(a>>i)&~X[i];return a;}
pair<b,b> eval(int g){
 b a,h;
 for(int i=1;i<8;i++)for(int j=0;j<i;j++)if(edge(g,i,j)){
  b z=X[(1<<i)|(1<<j)];
  h^=a&z;a^=z;
 }
 return {a,h};
}

int rk(b a,int r,int s){
 b c=moment(a);U p[37]={};int t=0;
 for(int i=0;i<37;i++)if(wt(ll[i])<=r){
  U v=0;for(int j=0;j<37;j++)if(wt(ll[j])<=s)v|=U(c[ll[i]|ll[j]])<<j;
  while(v){int k=__builtin_ctzll(v);if(!p[k]){p[k]=v;t++;break;}v^=p[k];}
 }
 return t;
}
int floor12(b a){return 2*rk(a,1,2)-rk(a,1,1);}
int floor22(b a){return rk(a,2,2);}
int main(){
 init(); setup();

 for(const auto& orbit:orbs){
  int f=orbit[0];
  vector<array<int,4>> mix;int cost[2]={0,0};
  for(int g:{f,f^((1<<28)-1)}){
  auto [a,h]=eval(g);
  vector<array<int,4>> d;
  vector<int>mincost(2,99);
  for(int i=0;i<512;i++){
    b p=a^Y[i&255]; if(i&256)p.flip();
    b z=unit^((A^Q)&p)^h;
    int r=floor12(z),s=floor22(z);
    for(int m=6;m<=24;m++)assert(max({r,s-m,m-s+2})>3);
    for(int j:{0,1}){
      int m=6*j;
      int low=max({r,s-m,m-s+2});
      mincost[j]=min(mincost[j],low);
    }
    d.push_back({i,r,s,int((A^p).count())});
  }
  int bo[2]={44,28};
  int ok=0;
  for(int j=0;j<2;j++)if(mincost[j]*4<=bo[j])ok|=1<<j;
  for(int j=0;j<2;j++)cost[j]+=mincost[j];
  mix.insert(mix.end(),d.begin(),d.end());
  if(g!=f||!ok)continue;
  cout<<g<<" "<<ok;for(auto x:mincost)cout<<" "<<x;cout<<endl;
  for(auto t:d)cout<<"  "<<t[0]<<" "<<t[1]<<" "<<t[2]<<" "<<t[3]<<endl;
  }
  if(cost[0]<=22||cost[1]<=14){
   cout<<f<<" mixed"<<endl;
   for(auto t:mix)cout<<"  "<<t[0]<<" "<<t[1]<<" "<<t[2]<<" "<<t[3]<<endl;
  }
 }
 return 0;
}
