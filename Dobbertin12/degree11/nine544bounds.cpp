#include <bits/stdc++.h>
using namespace std;
using U=unsigned __int128;
using L=unsigned long long;
int ix[512],size0[10];
int ct(U a){return (L)a?__builtin_ctzll(a):64+__builtin_ctzll(a>>64);}
U M[126][45];
U H(int a){return U(1)<<ix[a];}
void setup(){
 for(int i=0;i<512;i++)ix[i]=size0[__builtin_popcount(i)]++;
 int j=0;
 for(int i=0;i<512;i++)if(__builtin_popcount(i)==4){
  int n=0;for(int d:{1,2})for(int k=1;k<512;k++)if(__builtin_popcount(k)==d){
    if(!(k&i))M[j][n]=H(k|i);
    n++;
  }
  j++;
 }
}
int low(U a){
 if(!a)return 0;
 U w[45]={};
 for(U m=a;m;m&=m-1){
  auto h=M[ct(m)];
  for(int i=0;i<45;i++)w[i]^=h[i];
 }
 auto rk=[&](int a,int b){
  U p[126]={};int r=0;
  for(int i=a;i<b;i++)for(U x=w[i];x;){
    int j=ct(x);if(!p[j]){p[j]=x;r++;break;}
    x^=p[j];
  }
  return r;
 };
 int r1=rk(0,9),r2=rk(9,45);
 int v=2*(1+r1+r2);
 if(v<=32)return 32;
 if(v<=48)return 48;
 if(v<=56)return 56;
 if(v<=60)return 60;
 return max(v,64);
}
#include <algorithm>
using namespace std;
extern "C" int total(int*t,int*r,int m){
 auto possible=[&](int i,int d){
  if(i==4){int x=min(m,d),y=max(m,d);if(x==0)return y==92||y==108||y>=112;
   return x+y>=124||(x==32&&(y==80||y==88))||(x==56&&y==64);
  }
  int a[]={0,0,32,64};
  return 256*(m+d)-m*d>=256*a[i];
 };
 int v[4][200],n[4]={};
 for(int j=0;j<4;j++)for(int a=0;a<=378;a+=2)
 if((!a||a==32||a==48||a==56||a==60||a>=64)&&possible(t[j],a))v[j][n[j]++]=a;
 int lim=379;
 auto req=[](int d,int x){return d>=x?0:((x-d)*256+255-d)/(256-d);};
 for(int i=0;i<n[0];i++){
  int a=v[0][i];
  if(a+v[1][0]+v[2][0]+v[3][0]>=lim)break;
  for(int j=0;j<n[1];j++){
   int b=v[1][j];
   if(a+b+v[2][0]+v[3][0]>=lim)break;
   if(b<req(a,r[0]))continue;
   for(int k=0;k<n[2];k++){
    int c=v[2][k];
    if(a+b+c+v[3][0]>=lim)break;
    if(c<max(req(a,r[1]),req(b,r[2])))continue;
    int h=max({req(a,r[3]),req(b,r[4]),req(c,r[5])});
    int* z=lower_bound(v[3],v[3]+n[3],h);
    if(z!=v[3]+n[3])lim=min(lim,a+b+c+*z);
   }
  }
 }
 return lim;
}

// Minimize the sum of four Gram floors for the 2^15 possible
// inactive fourth terms on a cut when beta is zero.
extern "C" int minzero(int* inp){
 static bool first=true;
 static U K[32768];
 if(first){
  first=false; setup();
  vector<U> t={H(3|12)^H(3|48)};
  for(int a:{1,2}){
    for(int y:{4,8,16,32})t.push_back(H((60^y)|a));
    for(int f:{64,128,256})t.push_back(H(12|a|f)^H(48|a|f));
  }
  K[0]=H(60);
  for(int i=1;i<32768;i++)K[i]=K[i&(i-1)]^t[__builtin_ctz(i)];
 }
 U G[4]={};
 for(auto &v:G){int k=*inp++;while(k--)v^=H(*inp++);}
 int lim=1024;
 for(U h:K){
  int s=0;for(U g:G){s+=low(h^g);if(s>=lim)break;}
  lim=min(lim,s);
 }
 return lim;
}
