// Auxiliary product tables for detline1088.md.
#include<bits/stdc++.h>
using namespace std;
using W=unsigned long long;
constexpr int N=1<<21;
int Q,Cid[128],R[128],z=0,U[21],M[21][21],fk[35];W G[21][21],C;
int par(int a){return __builtin_parity(a);}
int lo(int a){return __builtin_ctz(a);}
int l64(W a){return __builtin_ctzll(a);}
int bits(int a){return __builtin_popcount(a);}
int wedge(int a,int b){int v=0;for(int x=a;x;x&=x-1)for(int y=b;y;y&=y-1)v^=M[lo(x)][lo(y)];return v;}
int trans(int a,int v){return a^(par((((v&21)<<1)^((v&42)>>1))&a)?v:0);}
int ops[128][21];
int root[N];
int findr(int i){while(root[i]!=i)i=root[i]=root[root[i]];return i;}
W mul(int a,int b){W v=0;for(int x=a;x;x&=x-1)for(int y=b;y;y&=y-1)v^=G[lo(x)][lo(y)];return v;}
W sq(int a){W v=0;for(int x=a;x;x&=x-1)v^=mul(x&-x,x&(x-1));return v;}
int remap[N];
int hr(int a){
 int p[7]={},r=0;for(int i=a;i;i&=i-1){int q=U[lo(i)],v=lo(q);p[v]^=q-(1<<v);p[lo(q-(1<<v))]^=1<<v;}
 int t[7]={};for(auto x:p)while(x){if(!t[lo(x)]){t[lo(x)]=x;r++;break;}x^=t[lo(x)];}return r/2;
}
int code[N];
int gram(W a){
 if(!a)return 0;
 int r=0,p[7]={},v[21]={};
 for(;a;a&=a-1){
  int m=fk[l64(a)];
  for(int i=m;i;i&=i-1)v[Cid[m^(i&-i)]]^=i&-i;
 }
 for(int x:v)while(x){if(!p[lo(x)]){p[lo(x)]=x;r++;break;}x^=p[lo(x)];}
 return 2+2*r;
}
void init(){
 int u=0,v=0;
 for(int i=1;i<128;i++)if(bits(i)==2){Cid[i]=u;U[u++]=i;}else if(bits(i)==4){Cid[i]=v;fk[v++]=127^i;}
 for(int i=0;i<21;i++)for(int j=0;j<21;j++)if(!(U[i]&U[j]))G[i][j]=1ull<<Cid[U[i]|U[j]];
 for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(i!=j)M[i][j]=1<<Cid[(1<<i)|(1<<j)];
 Q=(1<<Cid[3])^(1<<Cid[12])^(1<<Cid[48]);C=sq(Q);
 iota(root,root+N,0);
 for(int a:{1,2,4,8,16,32,5,20,64}){
  for(int i=0;i<21;i++){
   auto f=[&](int x){return a==64?(x==64?65:x):trans(x,a);};
   int e=U[i]&-U[i];ops[a][i]=wedge(f(e),f(U[i]^e));
  }
  for(int i=1;i<N;i++){
    int t=remap[i]=remap[i&(i-1)]^ops[a][lo(i)];
    int l=findr(i),m=findr(t);if(l!=m)root[max(l,m)]=min(l,m);
  }
  assert(remap[Q]==Q);
 }
 for(int i=0;i<N;i++)code[i]=hr(i);
 for(int i=0;i<N;i++)if(i<(i^Q)){int a=code[i],b=code[i^Q];code[i]=10*a+b;code[i^Q]=10*b+a;}
}
W gx[N]; int top6(W a,int b){
 int r=0;
 for(;a;a&=a-1){int m=fk[l64(a)]; for(int y=m;y;y&=y-1) if((b>>Cid[m^(y&-y)])&1)r^=y&-y;}
 return r;
}
int qf[N];int pm[34][34][34][2][2];
W basis[35];int value[35];
using T=array<int,7>;set<T> zero;
int main(){
 init();int ker=0;
 for(int i=0;i<21;i++){
  W v=mul(Q,1<<i);int s=1<<i;while(v&&basis[l64(v)])s^=value[l64(v)],v^=basis[l64(v)];
  if(v)basis[l64(v)]=v,value[l64(v)]=s;else ker=s;
 }
 assert(ker==Q);

 int all=0;
 for(int p=0;p<N;p++)if(findr(p)==p){
  for(int i=0;i<21;i++)gx[1<<i]=mul(p,1<<i),qf[1<<i]=top6(gx[1<<i],Q);
  for(int r=0;r<N;r++){
   if(r)gx[r]=gx[r&(r-1)]^gx[r&-r],qf[r]=qf[r&(r-1)]^qf[r&-r];
   int x=code[p],y=code[r],z=code[r^p];if(x>y||y>z)continue;
   W v=C^gx[r];int e=qf[r]==64,d=qf[r]!=0;
   auto &f=pm[x][y][z][e][d];int val=gram(v);f=f?min(f,1+val):1+val;
   if(!e)continue;
   int s=0;while(v&&basis[l64(v)])s^=value[l64(v)],v^=basis[l64(v)];
   if(!v)for(int t:{s,s^Q}){
    int l[]={code[t],code[t^p],code[t^r],code[t^p^r]};sort(l,l+4);
    zero.insert({x,y,z,l[0],l[1],l[2],l[3]});all++;
   }
  }
 }
 for(int x=0;x<34;x++)for(int y=x;y<34;y++)for(int z=y;z<34;z++)
 for(int e:{0,1})for(int d:{0,1})if(int v=pm[x][y][z][e][d])cout<<x<<" "<<y<<" "<<z<<" "<<e<<" "<<d<<" "<<v-1<<endl;
 for(auto t:zero){cout<<-1;for(int i:t)cout<<" "<<i;cout<<endl;}
 cout<<-2<<endl;
 // Pairwise differences of divided squares.
 int val[34][34][34];
 for(auto& a:val)for(auto& b:a)fill(begin(b),end(b),100);
 vector<W> gamma(N);
 for(int i=0;i<N;i++)gamma[i]=sq(i);
 for(int i=0;i<N;i++)if(findr(i)==i){
  for(int j=0;j<N;j++){
   int x=code[i],y=code[j];if(x>y)continue;
   int &v=val[x][y][code[i^j]];
   v=min(v,gram(gamma[i]^gamma[j]));
  }
 }
 for(int i=0;i<34;i++)for(int j=i;j<34;j++)for(int k=0;k<34;k++)
 if(val[i][j][k]<100)cout<<i<<" "<<j<<" "<<k<<" "<<val[i][j][k]<<endl;
}
