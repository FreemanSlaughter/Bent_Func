#include<bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
using B=unsigned long long;
int wt(B a){return __builtin_popcountll(a);}
int main(){
 B L=0,dd=0;B c[128]={},q[32768]={};B p[15]={};
 for(int e=0;e<64;e++){
  B b=1ULL<<e;
  int w=wt(e);if(!(w&2))L|=b;
  if(w==1||w==4||w==6)dd|=b;
  for(int i=0;i<128;i++)if(dot(e+64,i))c[i]|=b;
  int k=0;
  for(int i=0;i<6;i++)for(int j=0;j<i;j++){if(e>>i&e>>j&1)p[k]|=b;k++;}
 }
 int A[16],Q[16];
 for(int y=0;y<16;y++){Q[y]=(wt(y)+1)/2%2;A[y]=!y;}
 int ct=0,c1=0,c2=0,c3=0,mn=INT_MAX;
 map<tuple<int,int,int,int,int,int>,int> surv;
 for(int i=0;i<16384;i++){
  if(i)q[i]=q[i&(i-1)]^p[__builtin_ctz(i)];
  int r=100,s=100,r2=100,s2=100;vector<B> ux,uy;
  for(auto t:c){B d=q[i]^dd^t;r=min(r,wt(d&~L));s=min(s,wt(d&L));}
  if(8*min(r,s)+7*max(r,s)>82)continue;
  for(auto t:c){
   B d=q[i]^dd^t;
   if(wt(d&~L)==r)ux.push_back(d);else r2=min(r2,wt(d&~L));
   if(wt(d&L)==s)uy.push_back(d);else s2=min(s2,wt(d&L));
  }
  assert((r==1&&s==7&&ux.size()==1&&uy.size()==8&&r2-r>=14&&s2-s>=6)||
         (r==5&&s==3&&ux.size()==1&&uy.size()==1&&r2-r>=6&&s2-s>=6));
  for(B x:ux)for(B y:uy){
   ct++;
   for(int b:{0,1})for(int v:{1,3})for(int a=1;a<128;a++)if(a!=64){
    B R[16],m[16],D[16],d[16];int n=0,I=0;
    for(int u=0;u<16;u++){
     int t=dot(u,v)^b;
     R[u]=Q[u]?~c[a]:c[a];m[u]=t?~L:L;D[u]=t?y:x;
     d[u]=D[u]&~m[u];
     n+=wt(m[u]^R[u]);I+=wt(d[u]&~R[u]);
    }
    for(int w=0;w<16;w++){
     c1++;
     int E=608+I-8*wt(d[w]&~R[w]);
     int cap=32*((n==496?628:780)-E);
     if(cap<2560)continue;
     c2++;
     Vec even{};
     for(int u=0;u<16;u++)for(int e=0;e<64;e++){
      B z=1ULL<<e;
      int sign=((D[u]&z)!=0)^(w==u);
      if(z&~m[u]&R[u])even[64*u+e]=1-2*sign;
     }
     Vec t=even;
     int delta=64*(n/2)-4*fw(t.data());
     mn=min(mn,delta-cap);
     if(delta>cap)continue;
     c3++;
    }
   }
  }
 }
 cout<<ct<<" "<<c1<<" "<<c2<<" "<<c3<<" "<<mn<<endl;
 assert(ct==64&&c1==516096&&c2==258048&&c3==0&&mn==848);
}
