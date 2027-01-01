#include <bits/stdc++.h>
using namespace std;
#include "channel532.hpp"

int A[64],Q[64],G[64],W[2][128],low[2],F[16],L[16],n,C,labels[16],s[16],g;
int parity(int x,int f){return dot(x,f)^(f>>6);}
int form(int x,int p){int z=0,k=0;for(int i=0;i<6;i++)for(int j=0;j<i;j++,k++)z^=(x>>i)&(x>>j)&(p>>k);return z&1;}
int al(int i){return (i&1)^(n==496);}
long long checks=0,remain=0,refines=0,odd=0;
int mn=1000000,mnc=1000000;
int margin=INT_MAX;
void finish(int pol){
 // The 192 remaining records have K=A+alpha dot(u,y)+bR.
 assert(g==0||g==32767);
 int b=g!=0;
 int u=F[1]^F[0]^(b<<6);
 assert(u==0||u==63||__builtin_popcount(u)==1);
 const int a[]={212,-137,-197,-242,0,-954,620,-454};
 const int t[]={0,0,-64,1389,0,0,-2842,1517};
 int lower=(163+174)*1024*1024+86103;
 Vec E{},O{};
 for(int e=0;e<16;e++)for(int y=0;y<64;y++){
   int r=Q[y]^al(e), m=L[e]^1, q=m^r;
   int bit=dot(u,y);
   int z=y^(bit?(u==63?63:63^u):0);
   assert(Q[z]==Q[y]&&A[z]==(A[y]^(Q[y]&bit)));
   int gval=G[y]^parity(y,F[e]);
   assert(gval==(A[y]^(al(e)&bit)^(b&r)));
   assert((gval^(r&(b^bit)))==A[z]);
   int k=A[y]^(q&L[e]); // class after normalization
   int i=q+2*m+4*k;
   E[e*64+y]=a[i];O[e*64+y]=t[i]*(1-2*(k^form(e,pol)));
   int xcost=INT_MAX;
   for(int x0=-18;x0<=18;x0++)for(int x1=-18;x1<=18;x1++){
     int f=m?0:k;
     if((x0-2*q-4*f)%8||(x1-2*q-4*(f^m))%8)continue;
     if((x1-x0-4*m-8*m*(1-k))%16)continue;
     int v=x0+x1,d=x0-x1;
     xcost=min(xcost,a[i]*v+t[i]*d-163*v*v-174*d*d-86103*(!x0||!x1));
   }
   int zcost=INT_MAX;
   int j=A[y]^(L[e]&Q[y])^(e==15);
   for(int a0=-15+4*j;a0<=17;a0+=8)for(int a1=-15+4*(j^L[e]);a1<=17;a1+=8){
     int c=a0+a1,d=a0-a1;
     zcost=min(zcost,303*c-163*c*c-174*d*d);
   }
   lower+=xcost+zcost;
 }
 fw(E.data());fw(O.data());
 for(int x=0;x<1024;x++)lower-=max(abs(E[x]),303*32)+abs(O[x]);
 assert(lower>0);margin=min(margin,lower);
}
void compare(int w){
 Vec V{},Z{},gap{},gapodd{};int u=0;checks++;
 for(int i=0;i<16;i++)if(L[i])for(int y=0;y<64;y++){
    if(Q[y]==al(i))continue;
    V[i*64+y]=1-2*(G[y]^parity(y,F[i]));gap[i*64+y]=36;u++;
 }
 Vec tmp=V;
 int d=64*u-4*fw(tmp.data());
 mn=min(mn,d);mnc=min(mnc,224*w+d);
 int t=C-224*w;
 if(d>t)return;
 refines++;
 d=max(d,dual(V,gap,16,t));
 if(d>t)return;
 assert(n==528);
 for(int pol=0;pol<64;pol++){
   odd++;
   for(int i=0;i<16;i++)if(!L[i])for(int y=0;y<64;y++)if(Q[y]==al(i)){
      int val=G[y]^parity(y,F[i]);
      Z[i*64+y]=1-2*(val^form(i,pol));gapodd[i*64+y]=36-8*val;
   }
   int dt=dual(Z,gapodd,0,t-d);
   if(dt+d<=t){
    finish(pol);
    remain++;
   }
 }
}
void rec(int j,int m,int w){
 if(j==m){compare(w);return;}
 int i=labels[j],r=al(i);
 for(int f=(n==496?0:s[i]);f<128;f+=(n==496?1:64)){
   int t=w+W[r][f]-low[r];
   if(t*224+1536>C)continue;
   F[i]=f;rec(j+1,m,t);
 }
}
int minwt(int a,int y){return min(W[a][y],W[a][y+64]);}
void check528(){
 int b=0;
 while(minwt(0,b)!=low[0])b++;
 for(int t=0;t<=255;t++){
   int i=t&15,j=t>>4;
   if(t&&((i|j)&1 || i>=j || low[0]!=1))continue;
   for(int r=t?1:0;r<64;r++){
    if(!t&&r)break;
    int v[16]={};
    for(int k=0;k<16;k+=2){
      s[k]=b^((k==i||k==j)?r:0);
      v[k]=s[k]^(L[k]?0:r);
    }
    bool ok=true;
    for(int k=0;k<16;k+=2){
      int f=v[0];
      for(int z=2;z<=8;z*=2)if(z&k)f^=v[z]^v[0];
      if(v[k]!=f)ok=false;
    }
    if(!ok)continue;
    for(int a=0;a<64;a++)if(minwt(1,a)==low[1]){
      bool good=true;
      for(int k=1;k<16;k+=2){
       s[k]=v[k-1]^v[0]^a^((L[k]^L[1])?r:0);
       if(minwt(1,s[k])!=low[1])good=false;
      }
      if(good)rec(0,16,64);
    }
   }
 }
}
void transform(int* h){
 for(int s=1;s<64;s*=2)for(int j=0;j<64;j+=2*s)for(int k=j;k<j+s;k++){
   int a=h[k],b=h[k+s];h[k]=a+b;h[k+s]=a-b;
 }
}
void gamma(){
 int f[2][64]={};
 for(int y=0;y<64;y++)f[Q[y]][y]=1-2*G[y];
 for(int a=0;a<2;a++){
   transform(f[a]);
   for(int x=0;x<128;x++)W[a][x]=(36-8*a-((x&64)?-1:1)*f[a][x&63])/2;
   low[a]=*min_element(W[a],W[a]+128);
 }
}
void amp(int j,int k){
 static const int vals[]={2,6,10,14,18,22,26,34};
 static int v[6];
 if(j==6){
  for(int a=0;a<2;a++){
    int sum=0;
    for(int t=0;t<64;t++)if(__builtin_parity(t)==a){
      int x=0;for(int z=0;z<6;z++)x+=((t>>z)&1)?-v[z]:v[z];
      sum+=x*x-64*max(0,abs(x)-16);
    }
    assert(sum>=768);
    for(int x:v)if(x==22||x==26)assert(sum>768);
  }
  return;
 }
 for(int z=k;z<8;z++){v[j]=vals[z];amp(j+1,z);}
}
void flat(int mask,int* h){
 int x=(mask==0?0:55);
 for(int j=0;j<8;j++)h[x^((j&1)?x^63:0)^((j&2)?x^31:0)^((j&4)?x^47:0)]=1;
}
int main(){
 int c=0,H[2][64]={};flat(0,H[0]);flat(1,H[1]);amp(0,0);
 for(int i=0;i<16;i++)if((L[i]=__builtin_popcount(i)==0||__builtin_popcount(i)>=3))labels[c++]=i;
 assert(c==6);for(int i=0;i<16;i++)if(!L[i])labels[c++]=i;
 for(int y=0;y<64;y++){int k=__builtin_popcount(y);A[y]=k==0||k>=5;Q[y]=(k+1)/2%2;}
 int a=0,b=0;
 for(int p=0;p<32768;p++){
  for(int y=0;y<64;y++)G[y]=A[y]^form(y,p);
  for(int i=0;i<2;i++){
    for(int y=0;y<64;y++)G[y]^=H[i][y];
    gamma();assert(low[1]>=3);
    for(int y=0;y<64;y++)G[y]^=H[i][y];
  }
  gamma();
  g=p;
  for(int j=0;j<2;j++)for(int f=0;f<64;f++){
    int x=36-8*j-2*minwt(j,f);
    assert((x>=2&&x<=26&&(x%4)==2)||x==34);
  }
  if(low[0]+low[1]>=14){assert(low[0]>=7&&low[1]>=5);continue;}
  if(low[0]==1&&low[1]==7)a++;
  else{assert(low[0]==5&&low[1]==3);b++;}
  for(int j=0;j<2;j++){
   int h=0;
   for(int f:W[j]){
     if(f==low[j])h++;
     else assert(f>=low[j]+((low[0]==1&&j==0)?14:6));
   }
   assert(h==(j==1&&low[0]==1?8:1));
  }
  n=496;C=18304;
  rec(0,6,64);
 }
 cout<<"a="<<a<<" b="<<b<<endl;
 assert(a==2&&b==112&&checks==26000&&!remain&&mnc==18784&&!refines);
 cout<<"496 "<<checks<<" "<<remain<<" "<<mn<<" "<<mnc<<" "<<refines<<" "<<odd<<endl;
 checks=refines=remain=odd=0;mn=mnc=1000000;
 for(int p=0;p<32768;p++){
  for(int y=0;y<64;y++)G[y]=A[y]^form(y,p);
  gamma();if(low[0]+low[1]>=14)continue;g=p;
  n=528;C=23168;
  check528();
 }
 assert(checks==2944&&remain==192&&mnc==19536&&refines==256&&odd==12288&&margin==3418631);
 cout<<"margin "<<margin<<endl;
 cout<<"528 "<<checks<<" "<<remain<<" "<<mn<<" "<<mnc<<" "<<refines<<" "<<odd<<endl;
}
