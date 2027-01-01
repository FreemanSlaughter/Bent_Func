#include<bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
int pc(int a){return __builtin_popcount(a);}
int aff(int a,int b){return dot(a+64,b);}
int q(int g,int a,int n){
 int s=0,k=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)s^=(g>>k++)&(a>>i)&(a>>j);return s&1;}
int Q[16],A[16],L[64],d[64],p[64],u[64];
int ct[5]={},mx[5]={};
map<tuple<int,int,int,int>,int> survivors;
void run(int n,int typ,int g,int r,int s,int a){
 int k=0,i=0,t=0;Vec U{},O{},gap{};
 for(int e=0;e<64;e++)for(int y=0;y<16;y++){
   int j=16*e+y,b=aff(e,a),rr=Q[y]^b;
   int z=A[y]^q(g,y,4)^dot(16+y,b?s:r);
   int f=z^p[e];
   if(L[e]){if(!rr){k+=f;i+=f*p[e];}else U[j]=1-2*f;}
   else if(!rr){t+=z;O[j]=1-2*f;}
 }
 int E=7*(k+t)+6*(48-i);
 int C=(n==496?596:748)-E;
 if(C<0)return;
 int bu=32*C;
 Vec W=U;
 int delta=64*((n-64)/2)-4*fw(W.data());
 ct[0]++;mx[0]=max(mx[0],bu-delta);
 if(delta>bu)return;
 ct[1]++;gap.fill(36);
 int deep=delta;
 if(deep>bu)return;
 ct[2]++;
 gap.fill(36);
 for(int j=0;j<1024;j++){
   int y=j&15,e=j>>4,b=aff(e,a),z=A[y]^q(g,y,4)^dot(16+y,b?s:r);
   gap[j]-=8*z;
 }
 int om=dual(O,gap,0,bu-deep);
 if(om+deep>bu)return;
 ct[3]++;
 survivors[{n,typ,pc(a&63),bu-om-deep}]++;
}
int main(){
 for(int e=0;e<64;e++){
   int h=pc(e);L[e]=1^(h/2%2);d[e]=(h==1||h==4||h==6);
 }
 for(int y=0;y<16;y++){Q[y]=(pc(y)+1)/2%2;A[y]=!y;}
 int count=0;
 for(int g=0;g<32768;g++){
  for(int e=0;e<64;e++)u[e]=d[e]^q(g,e,6);
  for(int c=0;c<128;c++){
   int h=0;for(int e=0;e<64;e++)if(L[e])h+=u[e]^aff(e,c);
   if(h!=3)continue;
   count++;
   for(int e=0;e<64;e++)p[e]=u[e]^aff(e,c);
   for(int a=1;a<128;a++)if(a%64){
    int n=0;for(int e=0;e<64;e++)for(int y=0;y<16;y++)n+=Q[y]^aff(e,a)^L[e]^1;
    run(n,0,0,0,0,a);
    run(n,1,0,17,0,a);
    run(n,2,1,19,0,a);
   }
  }
 }
 assert(count==112&&ct[0]==42336&&ct[3]==0);
 cout<<"Quadratics "<<count<<" comparisons "<<ct[0]<<" even pass "<<ct[1]<<" odd pass "<<ct[3]<<endl;
 return 0;
}
