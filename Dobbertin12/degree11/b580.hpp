#pragma once
// S5 x S5 or S5 x S3 x S3 orbits on eight-variable quadratic parts and affine level lists.
#include<bits/stdc++.h>
using namespace std;
int wt(int x){return __builtin_popcount(x);}
int par(int x){return __builtin_parity(x);}
int id(int i,int j){return max(i,j)*(max(i,j)-1)/2+min(i,j);}
using Mat=array<int,8>;
int wedge(int a,int b){
 int m=0;
 for(int x=a;x;x&=x-1)for(int y=b;y;y&=y-1)
 if((x&-x)!=(y&-y))m^=1<<id(__builtin_ctz(x),__builtin_ctz(y));
 return m;
}
struct Map{
 int v[3][1024];
 Map(Mat p){int c[30]={};for(int i=1;i<8;i++)for(int j=0;j<i;j++)c[id(i,j)]=wedge(p[i],p[j]);
 for(int h=0;h<3;h++){
  v[h][0]=0;for(int i=1;i<1024;i++)v[h][i]=v[h][i&(i-1)]^c[h*10+__builtin_ctz(i)];
 }
 }
 int operator()(int x)const{return v[0][x&1023]^v[1][x>>10&1023]^v[2][x>>20];}
};
using Bits=bitset<256>;
using Spec=array<int,256>;
Bits A,P,Q,aff[512],quadr[28];
int even(int x){return (wt(x)+1)/2;}
int mode;
void init(){
 for(int x=0;x<256;x++){
  int l=mode?2-even(x&15)+even(x>>4&3)+even(x>>6):even(x&15)+even(x>>4);
  A[x]=(l==0||l==1||l==4||l==5);
  Q[x]=mode^(l&1);
  P[x]=!mode && !(even(x>>4)&1);
  for(int j=0;j<512;j++)aff[j][x]=par(x&j)^(j>>8);
  for(int i=1;i<8;i++)for(int j=0;j<i;j++)quadr[id(i,j)][x]=(x>>i&x>>j&1);
 }
 assert(A.count()==(mode?54:46)&&Q.count()==120);
}
vector<int> graphs(){
 vector<Map> G;
 for(int i=0;i<8;i++){
   Mat p;for(int j=0;j<8;j++)p[j]=1<<j;
   p[i]=i<4?15:mode?(i<6?48:192):240;
   for(int x=0;x<256;x++){
    int y=x^(((par(p[i]&x)^(x>>i))&1)<<i);
    assert(Q[x]==Q[y]&&A[x]==A[y]&&P[x]==P[y]);
   }
   G.emplace_back(p);
 }
 vector<int> reps;
 vector<bool>seen(1<<28);
 long long cnt=0;
 for(int i=0;i<(1<<28);i++)if(!seen[i]){
   reps.push_back(i);
   vector<int> v={i};seen[i]=true;
   for(int j=0;j<v.size();j++)for(auto&m:G){
    int y=m(v[j]);if(!seen[y]){seen[y]=true;v.push_back(y);}
   }cnt+=v.size();
 }
 assert(cnt==1<<28);return reps;
}
void transform(int *v){
 for(int i=1;i<256;i*=2)for(int j=0;j<256;j+=2*i)for(int k=0;k<i;k++){
  int x=v[j+k],y=v[j+k+i];v[j+k]=x+y;v[j+k+i]=x-y;
 }
}
Bits quad(int g){
 Bits f;
 for(int x=g;x;x&=x-1)f^=quadr[__builtin_ctz(x)];
 return f;
}
using WList=vector<pair<int,int>>;
WList V[2][2];Spec W[2][2];
int align(int g){
 for(int j=0;j<=1-mode;j++)for(int k:{0,1}){
  Bits f=A^quad(g);if(j)f^=P;
  Bits act=k?~Q:Q;
  auto& r=V[j][k];r.clear();
  for(int v=0;v<512;v++)r.emplace_back(((f^aff[v])&~act).count(),v);
  iter_swap(r.begin(),min_element(r.begin(),r.end()));
  assert(r[0].first>=10);
  for(int x=0;x<256;x++)W[j][k][x]=act[x]*(1-2*f[x]);
  transform(W[j][k].data());
 }
 return 0;
}
