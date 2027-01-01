#include<bits/stdc++.h>
using namespace std;
static unsigned char halfcache[1<<28];
static int rpow[]={1,9,81,729,6561};
inline int half(int h){
 auto &v=halfcache[h];
 if(v)return v-1;
 int r[8]={},b[8]={},a=0;
 for(int i=1;i<8;i++){
  r[i]=h&((1<<i)-1);h>>=i;
  for(int z=r[i];z;z&=z-1) r[__builtin_ctz(z)]|=1<<i;
 }
 for(int z:r)while(z){
   int k=__builtin_ctz(z);
   if(!b[k]){b[k]=z;a++;break;}
   z^=b[k];
 }
 assert(a%2==0);v=1+a/2;return a/2;
}
extern "C" void go(int nr,int nc,long long *g,int *map0,int *p,int *F){
 for(int j=0;j<nc;j++){
  int l[7][256];for(int t=0;t<7;t++){
   l[t][0]=0;
   for(int b=1;b<256;b++)l[t][b]=l[t][b&(b-1)]^map0[j*56+8*t+__builtin_ctz(b)];
  }
  for(int i=0;i<nr;i++){
   long long a=g[i];int h=0;
   for(int t=0;t<7;t++,a>>=8)h^=l[t][a&255];
   int s=0;for(int y=0;y<8;y++)s+=rpow[half(p[8*j+y]^h)];
   F[i*nc+j]=s;
  }
 }
}
using U=unsigned long long;
using L=unsigned __int128;
int list4[70],list2[28],num[256];
L pp[28][28],ps[4][128];
struct Tab{
 U a[8]; unsigned b[28];
};
Tab table[10][128];
int b1[5][5][9][29],z1[5][9][29];
int cost(int h,int d){
 if(h==4){
  if(d==0)return 40;
  if(d==16)return 68;
  if(d==24)return 84;
  if(d==28)return 92;
 }
 if(h==3&&!d)return 16;
 return 3*d;
}
extern "C" void setup(){
 int a=0,b=0,c=0;
 for(int j=0;j<256;j++){
  if(__builtin_popcount(j)==4)num[j]=a,list4[a++]=j;
  if(__builtin_popcount(j)==2)num[j]=b,list2[b++]=j;
  if(__builtin_popcount(j)==3)num[j]=c++;
 }
 for(int i=0;i<28;i++)for(int j=0;j<28;j++)if(!(list2[i]&list2[j]))pp[i][j]=L(1)<<num[255^list2[i]^list2[j]];
 for(int i=0;i<10;i++)for(int x=1;x<128;x++){
  auto &g=table[i][x];
  for(int t=x;t;t&=t-1){
   int d=list4[i*7+__builtin_ctz(t)];
   for(int h=d;h;h&=h-1)g.a[__builtin_ctz(h)]^=U(1)<<num[d^(h&-h)];
   for(int j=0;j<28;j++)if((d&list2[j])==list2[j])g.b[j]^=1<<num[d^list2[j]];
  }
 }
 auto mn=[](int d){return d==16?6:d==24?10:d==28?14:d==30?12:d-2;};
 vector<int> weights={16,24,28,30};for(int i=32;i<=64;i+=2)weights.push_back(i);
 for(int h=0;h<=4;h++)for(int i=0;i<=8;i++)for(int j=0;j<=28;j++){
  int lo=i?2+2*i+j:0;
  int w=0;while(w<lo|| (w&&w<32&&((w!=16&&w!=24&&w!=28&&w!=30)||mn(w)<j)))w+=2;
  z1[h][i][j]=min(cost(h,w),w<=30?cost(h,30):999);
  for(int k=0;k<=4;k++){
   int r=1000;
   for(int a:weights)for(int b:weights){
    if(a+b-a*b/128.<w||mn(a)+mn(b)<j)continue;
    int y=cost(h,a)+cost(k,b);
    if(h==4&&a==28&&j-mn(b)>=14)y+=4;
    if(k==4&&b==28&&j-mn(a)>=14)y+=4;
    if(h==4&&a==32&&j-mn(b)>=16)y+=8;
    if(k==4&&b==32&&j-mn(a)>=16)y+=8;
    r=min(r,y);
   }
   b1[h][k][i][j]=r;
  }
 }
}
L divsq(int h){
 L t=0;
 for(int i=h;i;i&=i-1)for(int j=i&(i-1);j;j&=j-1)t^=pp[__builtin_ctz(i)][__builtin_ctz(j)];
 return t;
}
template <class T,int n,int m> inline int rk(T (&a)[n]){
 T b[m]={};int h=0;
 for(T t:a)while(t){
  int j=__builtin_ctzll(t);
  if(!b[j]){b[j]=t;h++;break;}
  t^=b[j];
 }
 return h;
}
int rankscore(L t){
 if(!t)return 0;
 Tab r=table[0][int(t&127)]; t>>=7;
 for(int j=1;j<10;j++,t>>=7){
  auto &u=table[j][int(t&127)];
  for(int k=0;k<8;k++)r.a[k]^=u.a[k];
  for(int k=0;k<28;k++)r.b[k]^=u.b[k];
 }
 return 32*rk<U,8,56>(r.a)+rk<unsigned,28,28>(r.b);
}
extern "C" int evalcut(int *p){
 int r[8],t[8]={},P[8][8]; L g[8];
 for(int i=0;i<8;i++){
  r[i]=half(p[i]);g[i]=divsq(p[i]);t[i]=cost(r[i],0);
  for(int j=0;j<i;j++){
   int w=rankscore(g[i]^g[j]),a=w>>5,b=w&31;
   t[i]+=z1[r[j]][a][b]; t[j]+=z1[r[i]][a][b];
   P[i][j]=P[j][i]=b1[r[i]][r[j]][a][b];
  }
 }
 int m=0;
 for(int j=1;j<8;j++){
  int z=0;for(int i=0;i<8;i++)if(i<(i^j))z+=P[i][i^j];m=max(m,z);
 }
 return min(m,*min_element(t,t+8));
}
extern "C" int test(int *p,int n,int cap){
 int hi=0;
 for(int i=0;i<n&&hi<=cap;i++)hi=max(hi,evalcut(p+8*i));
 return hi;
}
