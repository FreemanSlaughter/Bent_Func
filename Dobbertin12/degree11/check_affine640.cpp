#include<bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
int main(){
 int A[64],Q[64];vector<int>labels,flips;
 for(int e=0;e<16;e++)if(__builtin_popcount(e)==1||__builtin_popcount(e)==2)labels.push_back(e);
 for(int y=0;y<64;y++){int k=__builtin_popcount(y);A[y]=k==0||k>=5;Q[y]=(k+1)/2%2;}
 for(int k=0;k<1024;k++){
   bool ok=true;
   for(int i=1;i<32;i++){
     int x=0;for(int j=0;j<10;j++)x|=dot(labels[j]|16,i)<<j;
     if((k^x)<k)ok=false;
   }
   if(ok)flips.push_back(k);
 }
 int total[2]={},margin=1000000;
 for(int g=0;g<32768;g++){
  int signs[64]={},mi=19,sec=19;
  for(int y=0;y<64;y++){
    int x=0,k=0;for(int i=0;i<6;i++)for(int j=0;j<i;j++)x^=(g>>k++)&(y>>i)&(y>>j);
    signs[y]=1-2*(A[y]^(x&1));
  }
  for(int i=0;i<64;i++){
   int t=0;for(int y=0;y<64;y++)t+=(1-Q[y])*(1-2*dot(i,y))*signs[y];
   int w=(36-abs(t))/2;
   if(w<mi){sec=mi;mi=w;}else sec=min(sec,w);
  }
  if(mi!=7&&mi!=5)continue;
  total[mi==7]++;
  assert(sec-mi>=(mi==5?6:2));
  Vec U{},X{},G{};
  for(int e=0;e<16;e++)for(int y=0;y<64;y++){
   if(__builtin_popcount(e)==1||__builtin_popcount(e)==2){
    X[e*64+y]=(1-Q[y])*signs[y];G[e*64+y]=36;
   }else U[e*64+y]=Q[y]*signs[y];
  }
  int t=29312-224*16*mi+320*mi-64*168+4*fw(U.data());
  if(t<0)continue;
  for(int k:flips){
    Vec w=X;
    for(int j=0;j<10;j++)if(k>>j&1)for(int y=0;y<64;y++)w[64*labels[j]+y]*=-1;
    int d=dual(w,G,0,t);
    margin=min(margin,d-t);
    assert(d>t);
  }
 }
 assert(total[0]==112&&total[1]==980);
 cout<<total[0]<<" "<<total[1]<<" margin "<<margin<<endl;
 int cases=0;
 for(int h=0;h<=4;h++)for(int t=0;t<=h;t++)
  for(int a=0;a<=6;a++)for(int b=0;b<=10;b++)for(int r=0;r<=6-a;r++){
    if(a==1)continue;
    if(a==0&&t>0&&b<4-t)continue;
    if(a==0&&t==0&&b>0&&b<4)continue;
    if(t==0&&b==1)continue;
    if(!b&&a>t&&6-a>t)continue;
    int E=112+192*(2*h-t)-6*h+98*(a+b)+238*r
      -204*min(h-t,r)-114*min(t,max(0,r-h+t))-84*min(a,max(0,h-r));
    if(E>604)continue;
    int allowance=a<3?4:a<5?12:28;
    if(2048*allowance+512*(10+29*r+17*a)<192*256)continue;
    assert(!h&&!t&&a==3&&b==2&&!r&&E==602);
    cases++;
  }
 assert(cases==1);
 cout<<"Small budget profiles "<<cases<<endl;
 auto circ=vector<int>{0,7,11,13,14,15};
 int num=0;
 for(int t:{3})for(int a=0;a<=(t?7:0);a++){
  if(t&&a!=1&&a!=3&&a!=7)continue;
  for(int b=t==3?1:0;b<(t==3?64:1);b++){
   if(t==3&&a==b)continue;
   int ls[16]={};ls[0]=a;ls[7]=t==2?a:b;ls[11]=t==3?a^b:0;
   for(int e:labels)for(int i=0;i<4;i++)if(__builtin_parity(e)^(e>>i&1))ls[e]^=ls[0]^ls[15^(1<<i)];
   for(int e:labels)ls[e]^=ls[0];
   int mins=100000;
   for(int j=t?0:1;j<(1<<max(t,1));j++){
    int k=0,ix=0,d=0;
    Vec V{},G{},X{};
    for(int e:labels)for(int y=0;y<64;y++)if(!Q[y]){
     X[e*64+y]=1-2*(A[y]^dot(y,ls[e]));
     G[e*64+y]=36-8*A[y];
    }
    for(int i=0;i<6;i++)for(int y=0;y<64;y++){
      int e=circ[i];
      int de=dot(y,ls[e])^(j>>i&1);int f=A[y]^de;
      d+=de;
      if(!Q[y]){k+=f;ix+=f*de;}
      else V[e*64+y]=1-2*f;
    }
    int dd=64*168-4*fw(V.data());
    int target=29312-192*(d-ix)-224*(k+10)-dd;
    for(int f:flips)if(__builtin_parity(f^j)){
      Vec W=X;
      for(int i=0;i<10;i++)if(f>>i&1)for(int y=0;y<64;y++)W[64*labels[i]+y]*=-1;
      int c=target<0?0:dual(W,G,0,target);
      mins=min(mins,c-target);
      assert(c>target);num++;
    }
   }
  }
 }
 cout<<"Three slopes "<<num<<endl;
 assert(num==3*62*8*16);
}
