// Remaining slope tests in family448.md, with assertions enabled.
#include<bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
int A[64],Q[64],L[16],m[16],s[64],n,v,B,cf[16],t[16];
int cost[2][2][64][2],fee[16][64][2];
long long tested=0,total=0,passed=0,passed2=0,saved=0;
int use=6;
void init(int nv,int nn){
 v=nv;n=nn;B=(n==496?828:980);
 for(int y=0;y<64;y++){
  int w=__builtin_popcount(y);
  A[y]=!w||w>=5;Q[y]=((w+1)/2)%2;s[y]=dot(v,y);
 }
 int h=0;
 for(int i=0;i<16;i++){
  int x=__builtin_popcount(i);
  L[i]=!x||x>=3;
  for(int y=0;y<64;y++)h+=L[i]^s[y]^Q[y];
 }
 assert(h==496||h==528);
 for(int i=0;i<16;i++)m[i]=L[i]^(h!=n);
}
int aff(int x,int f){return dot(x,f)^(f>>5);}
void setup(int p){
 for(int j:{0,1})for(int r:{0,1})for(int f=0;f<64;f++){
  auto &c=cost[j][r][f]; c[0]=c[1]=10000;
  int k=0;
  for(int y=0;y<64;y++)if(s[y]==r&&!Q[y])k+=A[y]^aff(y/2,f);
  for(int j1=0;j1<64;j1++)for(int b:{0,1}){
   int u=0,l=0;
   for(int y=0;y<64;y++)if(s[y]==r){
     u+=aff(y/2,j1^f)*(Q[y]||!(A[y]^aff(y/2,f)));
   }else if(!Q[y])l+=A[y]^aff(y/2,j1^(j*p))^b;
   int h=!!((j1^f)&31),z=6*u+7*k+use*l;
   c[h]=min(c[h],z);
  }
 }
}
int V[16][64][64],O[16][64][64];
void initv(){
 for(int i=0;i<16;i++)for(int f=0;f<64;f++)for(int y=0;y<64;y++){
   int sg=1-2*(A[y]^aff(y/2,f)^L[i]*Q[y]);
   V[i][f][y]=(s[y]==m[i])*Q[y]*sg;
   O[i][f][y]=(s[y]!=m[i])*(1-Q[y])*sg;
 }
}
int pm,hh,ww;
void check(int budget){
 total++;
 Vec U{},odd{},gap{};
 for(int i=0;i<16;i++)copy_n(V[i][cf[i]],64,&U[64*i]);
 Vec Z=U;
 int z=64*((n-64)/2)-4*fw(Z.data());
 if(z>budget)return;
 passed++;
 for(int i=0;i<16;i++)copy_n(O[i][cf[i]],64,&odd[64*i]);
 gap.fill(36);
 auto h=odd;int od=0;fw(h.data());for(int u:h)od+=abs(u);
 int op=4*(36*((n+64)/2)-od);
 assert(z+op>budget);
}
int costc[16][2][2],low[17];
void dfs(int j,int parity,int rem,array<int,3> q){
 if(j==16){
   if(!parity)return;
   int l=q[2];
   if(l+48>rem)return;
   check(32*(rem-l));
   return;
 }
 for(int r=0;r<=1;r++){
  if(j==15&&r==parity)continue;
  int a=costc[j][r][0],b=costc[j][r][1];
  int x=q[0]+a,y=min(q[0]+b,q[1]+a),z=min(q[1]+b,q[2]+min(a,b));
  if(min({x,y,z})+low[j+1]+48>rem)continue;
  cf[j]=(cf[j]&31)+32*r;
  dfs(j+1,parity^r,rem,{x,y,z});
 }
}
void run(){
 tested++;
 for(int i=15;i>=0;i--){
   low[i]=10000;
   for(int c:{0,1})for(int h:{0,1})low[i]=min(low[i],costc[i][c][h]=cost[t[i]][m[i]][(cf[i]&31)+32*c][h]);
   low[i]+=low[i+1];
   if(low[i]>B-ww-48)return;
 }
 dfs(0,0,B-ww,{0,10000,10000});
}
void varying(){
 tested=total=passed=0;
for(pm=1;pm<32;pm++){
   int off=56;
   for(int k=0;k<128;k++){
    int fee=0;
    for(int y=0;y<64;y++)if(!A[y])fee+=s[y]*dot(pm,y/2)^dot(k,y)^(k>>6);
    off=min(off,fee);
   }
   ww=24*off;setup(pm);
   for(hh=0;hh<2;hh++){
    for(int i=0;i<16;i++)t[i]=(i&1)^hh;
    for(int a=0;a<16;a++)for(int b:{0,1}){
     int wt=0;for(int i=0;i<16;i++)if(!t[i])wt+=dot(i/2,a)^(a>>3)^L[i]*b;
     if(wt!=0&&wt!=2)continue;
     for(int r=wt?1:0;r<(wt?32:1);r++)for(int j=0;j<32;j++){
       for(int i=0;i<16;i++)cf[i]=r*(dot(i/2,a)^(a>>3)^L[i]*b)^(j*t[i]);
       run();
     }
    }
   }
  }

 cout<<"varying mask "<<v<<" n "<<n<<" slopes "<<tested<<" signs "<<total<<" even survivors "<<passed<<" final 0"<<endl;
}

int pop(int i){return __builtin_popcount(i);}
vector<vector<int>> rec={
#include "orbits448.hpp"
};
int he[2][64][2],fee0[2][64][4];
int loss(int r,int f,int l,int u){
 int k=0,p=0,b=0;
 for(int y=0;y<64;y++){
   int a=A[y]^aff(y/2,f),z=A[y]^aff(y/2,l)^u*s[y];
   if(s[y]!=r){p+=z*!Q[y];continue;}
   k+=a*!Q[y];b+=(a^z)*(Q[y]||!a);
 }
 return 7*k+6*p+6*b;
}
void make(){
 for(int r:{0,1})for(int f=0;f<64;f++){
  he[r][f][0]=he[r][f][1]=10000;
  for(int l=0;l<64;l++)for(int u:{0,1}){
   int h=!!(l&31),d=loss(r,f,l,u);
   he[r][f][h]=min(he[r][f][h],d);
   if(!h)fee0[r][f][2*u+(l>>5)]=d;
  }
 }
}
int npass,hpass,npass2,zpass;
vector<int>quads;
void constants(int c){
 if(pop(c)<=5)return;
 int cost=0;
 Vec U{},odd{},gap{};
 for(int i=0;i<16;i++){
   int a=32*((c>>i)&1);
   cost+=min(he[m[i]][a][0],he[m[i]][a][1]);
   copy_n(V[i][a],64,&U[64*i]);
   copy_n(O[i][a],64,&odd[64*i]);
 }
 int budget=32*(B-cost);
 if(budget<1536)return;
 gap.fill(36);
 int de=dual(U,gap,16,budget);
 if(de<=budget)assert(dual(odd,gap,0,budget-de)+de>budget);
}
void test(int w,int l,int c){
 int x[17]={};
 for(int i=0;i<16;i++){
   cf[i]=l*((w>>i)&1)+32*((c>>i)&1);
   int a=he[m[i]][cf[i]][0],b=he[m[i]][cf[i]][1];
   for(int j=i+1;j>0;j--)x[j]=j>i?x[j-1]+b:min(x[j-1]+b,x[j]+a);
   x[0]+=a;
 }
 int d1=*min_element(x+8,x+17);
 if(min(x[0],d1)+48>B)return;
 npass++;
 Vec U{},odd{},gap{};
 for(int i=0;i<16;i++)copy_n(V[i][cf[i]],64,&U[64*i]);
 Vec Z=U;
 int de=64*((n-64)/2)-4*fw(Z.data());
 if(de>(B-min(x[0],d1))*32)return;
 npass2++;
 int d0=B+1;
 if(de<=(B-x[0])*32)for(int a=0;a<32;a++){
   int y=0;
   for(int i=0;i<16;i++){
     int j=2*dot(i+16,a);
     y+=min(fee0[m[i]][cf[i]][j],fee0[m[i]][cf[i]][j+1]);
   }
   if(y>=d0||y*32+de>B*32)continue;
   for(int t:quads){
    int q=0;
    for(int i=0;i<16 && q<d0;i++)q+=fee0[m[i]][cf[i]][2*dot(i+16,a)+((t>>i)&1)];
    if(q<d0){d0=q;}
   }
 }
 int t=32*(B-min(d0,d1));
 if(de>t)return;
 hpass++;
 gap.fill(36);
 for(int i=0;i<16;i++)copy_n(O[i][cf[i]],64,&odd[64*i]);
 int de2=dual(U,gap,16,t);
 if(de2>t)return;
 int om=dual(odd,gap,0,t-de2);
 if(om+de2>t)return;
 assert(om+de2>32*(B-d1));
 assert(pop(w)==6 && (c&~w)==0);
 zpass++;
}
int main(){
 for(int i=0;i<65536;i++){
  int a=0;for(int j=0;j<16;j++)if(i>>j&1)a^=16+j;
  if(a==0)quads.push_back(i);
 }
 for(int a:{1,3,7})for(int b:{496,528}){
  init(a,b);initv();make();varying();
  npass=npass2=hpass=zpass=0;
  for(auto& r:rec){
    if(r[0]==0){
      for(int i=1;i<r.size();i++)constants(r[i]);
    }else for(int l=1;l<32;l++)for(int i=1;i<r.size();i++)test(r[0],l,r[i]);
  }
  cout<<"constant mask "<<v<<" n "<<n<<" local "<<npass<<" even "<<npass2
      <<" affine "<<hpass<<" reduced to slope448 "<<zpass<<endl;
 }
}
