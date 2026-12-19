// Kavut–Yücel §3.1 warm starts. Walsh basis pairs the two high bits in reverse order.
#include <algorithm>
#include <array>
#include <cassert>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
using namespace std;
constexpr int N=2048;
const string seed[]={
 "68B7EF2DA03B0D3EA00DB6A96DD99AEAFDB9C842B6D5DC8C4526CE0DD29020DB"
 "B75FE3314568344E73688FF0CB2482E065231869E1AA4583765CC491F8A8DB12",
 "125425D30A398F36508C06817BEE122E250D973314F976AED58A3EA9120DA4FE"
 "0E4D4575C42DD0426365EBA7FC5F45BE9B2F336981B5E1863618F49474F6FE00",
 "3740B6A118A1E19642A85E2B7E2F3C3CB65FA0D95EC9DB1EA92BDB3666185AE0"
 "087F5FE6E0757106A12FC918754C40E8A1BCCB7A714032A8961456E066E8A801"
};
int sign(int t,int j){
 char c=seed[t][127-((j&511)>>2)];
 int x=j&511;
 bool altered=(j<512||j>=1536)&&(x==74||x==81||x==124||x==137||x==164||x==191||x==271||x==276||x==290||x==471||x==481||x==506);
 return (altered^(int((c<='9'?c-'0':c-'A'+10)>>(j%4))&1)^(j>=512))?-1:1;
}
int act(int x,int a,int b){
 int y=x>>9; x&=511;
 if(a==1) x=((x>>3)|(x<<6))&511;
 if(a==2){int z=0;for(int i=0;i<9;i++)z+=((x>>i)&1)<<(8-i);x=z;}
 if(b==1&&y) y=y%3+1;
 if(b==2&&y&&y<3) y=3-y;
 return x|(y<<9);
}
int dot(int x,int y){int a=(x&511)|((x&512)<<1)|((x&1024)>>1);return __builtin_parity(a&y)?-1:1;}
using vec=array<int,N>;
struct Group{
 vector<vector<int>> orbs;
 vector<vec> matrix;
 int n=0;
 vec mult,orig;
 Group(int mode,int t){
  vector<pair<int,int>> gens={{1,(mode==1||mode==5)?1:0}};
  if(mode<4)gens.push_back({2,mode==0?0:2});
  if(mode==2||mode==6)gens.push_back({0,2});
  if(mode==3)gens.push_back({0,1});
  vec seen{};
  for(int i=0;i<N;i++)if(!seen[i]){
   vector<int> o={i};seen[i]=1;
   for(size_t j=0;j<o.size();j++)for(auto [a,b]:gens){
    int k=act(o[j],a,b);
    if(!seen[k]) {o.push_back(k);seen[k]=1;}
   }
   orig[n]=sign(t,i);
   for(int j:o) assert(orig[n]==sign(t,j));
   mult[n++]=o.size();
   orbs.push_back(o);
  }
  matrix.resize(n);
  for(int i=0;i<n;i++) for(int j=0;j<n;j++){
   int c=0;for(int x:orbs[i]) c+=dot(x,orbs[j][0]);
   matrix[i][j]=c;
  }
 }
 void save(vec &f,int peak,int count,int round,int step,int mode,int t){
  string hex(512,'0');vec a{};
  for(int i=0;i<n;i++)for(int x:orbs[i])a[x]=f[i];
  int d=0,pk=0,ct=0;
  for(int i=0;i<N;i++)d+=a[i]!=sign(t,i);
  for(int i=0;i<512;i++){
   int m=0;for(int j=0;j<4;j++)m|=(a[4*i+j]<0)<<j;
   hex[511-i]="0123456789abcdef"[m];
  }
  for(int k=1;k<N;k*=2)for(int i=0;i<N;i++) if(!(i&k)){
     int p=a[i],q=a[i+k];a[i]=p+q;a[i+k]=p-q;
  }
  for(auto y:a)pk=max(pk,abs(y));
  for(auto y:a)ct+=abs(y)==pk;
  assert(pk==peak&&ct==count);
  cout<<"record "<<mode<<' '<<t<<' '<<round<<' '<<step<<' '<<d<<' '<<pk<<' '<<ct<<' '<<hex<<endl;
 }
};
int main(int argc,char**argv){
 bool cold=(argc>3);int rounds=argc>1?atoi(argv[1]):200,steps=argc>2?atoi(argv[2]):50000;mt19937 rg(41983);
 int best=2048,mct=2048;
 for(int r=0;r<rounds;r++){
  int modes[]={0,2,4,6};int mode=modes[r%4],t=0;
  Group g(mode,t);int n=g.n;
  vec f=g.orig,w{},tw;
  int tilt=(r/14)%3;
  int start=cold?1+(r/42)%8:10+rg()%45;
  for(int j=0;j<start;j++)f[rg()%n]*=-1;
  for(int j=0;j<n;j++)for(int k=0;k<n;k++)w[k]+=f[j]*g.matrix[j][k];
  int score=1<<30,bp=2048,bc=2048,acc=0;
  int cap=cold?(tilt==0?56:tilt==1?52:48):(tilt==0?54:tilt==1?50:46);
  double temp=1;
  for(int s=0;s<steps;s++){
   if(!(s%64))temp=cold?(150.0+((r/21)%5)*410.0)*exp(-4.0*double(s)/steps):16000.0*exp(-5.9*double(s)/steps);
   int i=rg()%n,j=(rg()%3)?i:rg()%n;
   int ai=2*f[i],aj=i==j?0:2*f[j];
   int *x=g.matrix[i].data(),*y=g.matrix[j].data();
   int sc=0,pk=0;
   for(int k=0;k<n;k++){
    int v=w[k]-ai*x[k]-aj*y[k];tw[k]=v;
    int a=abs(v),b=max(a-cap,0),c=max(a-54,0);
    sc+=g.mult[k]*(b*b+2*c*c);
    pk=max(pk,a);
   }
   if(pk<=bp){
    int count=0;
    for(int k=0;k<n;k++)if(abs(tw[k])==pk)count+=g.mult[k];
    if(pk<bp||count<bc){bp=pk;bc=count;}
    if(pk<best||(pk==best&&count<mct)){
      best=pk;mct=count;
      if(pk<=68){
        auto q=f;q[i]*=-1;if(i!=j)q[j]*=-1;
        g.save(q,best,mct,r,s,mode,t);
      }
      if(pk<=54)return 0;
    }
   }
   if(sc<=score||(sc-score<24*temp&&rg()<4294967296.0*exp(double(score-sc)/temp))){
    f[i]*=-1;if(i!=j)f[j]*=-1;
    copy_n(tw.begin(),n,w.begin());score=sc;acc++;
   }
  }
  cout<<"trial "<<r<<' '<<mode<<' '<<t<<' '<<n<<' '<<bp<<' '<<bc<<' '<<acc<<endl;
 }
 cout<<"total "<<rounds<<' '<<steps<<' '<<1LL*rounds*steps<<' '<<best<<' '<<mct<<endl;
}
