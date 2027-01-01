// Wt T=544, bit order x1,x2,x3,u,a,b,c,d,free x 3
#include <bits/stdc++.h>
using namespace std;
using A=array<int,256>;
int mono(int a,int b){int r=0,j=0;for(int i=0;i<8;i++)for(int k=0;k<i;k++)r|=(((a>>i&b>>k)^(a>>k&b>>i))&1)<<j++;return r;}
int total; int B[256][256],H[28][256],T[256];
void test(int k,vector<int>v,int g){
 int r[2048];
 for(int x=0;x<256;x++){
  int q=T[x];for(int m=g;m;m&=m-1)q^=H[__builtin_ctz(m)][x];
  for(int y=0;y<8;y++){
   int h=q^(k&&((y&3)==3));
   for(int i=0;i<int(v.size());i++)h^=(y>>(i+2*k))&B[v[i]][x];
   r[x+256*y]=1-2*h;
  }
 }
 for(int t=1;t<2048;t*=2)for(int i=0;i<2048;i+=2*t)for(int j=i;j<i+t;j++){
  int a=r[j],b=r[j+t];r[j]=a+b;r[j+t]=a-b;
 }
 int c[129]={},a=0,left=1144;
 for(int h:r){assert(h%16==0);c[abs(h)/16]++;}
 for(int i=128;i;i--){int b=min(c[i],left);a+=b*i;left-=b;}
 if(a<8*(32+240+36))return;
 cout<<k<<' '<<g;
 for(int h:v)cout<<' '<<h;
 cout<<":";
 for(int i=128;i;i--)if(c[i])cout<<' '<<i<<'.'<<c[i];
 cout<<":";
 for(int i=1;i<=7;i++){
  int j=8,done=0,u[4]={};
  for(int x=0;x<2048&&done<4;x++){
   int t=r[x],s=r[x^i],p=r[x^j],q=r[x^i^j],f[4]={t+s+p+q,t-s+p-q,t+s-p-q,t-s-p+q};
   for(int z=0;z<4;z++)if(!u[z]&&f[z]){assert(__builtin_popcount(abs(f[z]))==1);u[z]=12-__builtin_ctz(abs(f[z]));done++;}
  }
  assert(done==4);cout<<' ';for(int val:u)cout<<val-1;
 }
 cout<<'\n';
}
vector<A> transforms;
void setup(){
 for(int i=0;i<256;i++){
   for(int j=0;j<256;j++)B[i][j]=__builtin_parity(i&j);
   T[i]=(!(i&7))^((i>>3)&((i>>4)&(i>>5)^(i>>6)&(i>>7))&1);
   int z=0;for(int j=0;j<8;j++)for(int k=0;k<j;k++)H[z++][i]=(i>>j)&(i>>k)&1;
 }
 auto gen=[](int u,int v){
  A p;
  for(int i=0;i<256;i++)p[i]=i^(B[u][i]?v:0);
  transforms.push_back(p);
 };
 for(int i:{1,2,4})for(int j:{1,2,4})if(i!=j)gen(i,j);
 for(int i=16;i<256;i*=2)gen(i,8);
 for(int i=16;i<256;i+=16)gen(((i&80)<<1)^((i&160)>>1),i);
}
int code(vector<int>v){
 int p[8]={};
 for(int x:v)while(x){
  int j=31-__builtin_clz(x);
  if(!p[j]){p[j]=x;break;}
  x^=p[j];
 }
 int c=0;
 for(int i=0;i<8;i++)if(p[i]){
  for(int j=0;j<i;j++)if(p[i]>>j&1)p[i]^=p[j];
  c=256*c+p[i];
 }
 return c;
}
void orbit(int k,vector<int>v,unordered_set<int>&done){
 int x=code(v);
 if(done.count(x))return;
 done.insert(x);
 vector<int> q={x};
 vector<int> sym;
 int s=0;
 for(unsigned t=0;t<q.size();t++){
  int j=0;
  for(auto &p:transforms){
   vector<int>w;for(int h=q[t];h;h>>=8)w.push_back(p[h&255]);
   int a=code(w);
   if(t==0&&a==x)sym.push_back(j);
   if(done.insert(a).second)q.push_back(a);
   j++;
  }
 }
 int piv[28]={};
 auto red=[&](int a){
  for(int j=0;j<28;j++)if(a>>j&1)a^=piv[j];
  return a;
 };
 auto add=[&](int a){a=red(a);if(a)piv[__builtin_ctz(a)]=a;};
 for(int y:v)for(int j=1;j<256;j*=2)add(mono(y,j));
 for(int z=1;z<256;z*=2){
   int f=0;for(int m:{7,56,200})if(m&z){int h=m^z;f^=mono(h&-h,h^(h&-h));}add(f);
 }
 vector<int>cols;int all=0;
 for(int j=0;j<28;j++)if(!piv[j]){cols.push_back(j);all|=1<<j;}
 vector<array<int,28>>maps;
 for(int j:sym){
  array<int,28>row={};
  int h=0;for(int a=0;a<8;a++)for(int b=0;b<a;b++)row[h++]=red(mono(transforms[j][1<<a],transforms[j][1<<b]));
  maps.push_back(row);
 }
 unordered_set<int>seen;
 for(int m=all;;m=(m-1)&all){
  if(seen.insert(m).second){
   test(k,v,m);s++;
   vector<int> qq={m};
   for(unsigned t=0;t<qq.size();t++)for(auto &f:maps){
    int y=0;for(int a=qq[t];a;a&=a-1)y^=f[__builtin_ctz(a)];
    if(seen.insert(y).second)qq.push_back(y);
   }
  }
  if(!m)break;
 }
 total+=s;
 assert(seen.size()==1ull<<cols.size());
}
void go(int k,int l,vector<int>&v,vector<int>&u,unordered_set<int>&done){
 if(v.size()==l){orbit(k,v,done);return;}
 for(int i=(v.empty()?1:v.back()+1);i<256;i++){
  bool ok=true;
  for(int a:u)if((a^i)<i){ok=false;break;}
  if(!ok)continue;
  int n=u.size();for(int j=0;j<n;j++)u.push_back(u[j]^i);v.push_back(i);go(k,l,v,u,done);v.pop_back();u.resize(n);
 }
}
int main(){
 setup();
 for(int k:{0,1})for(int l=1-k;l<=3-2*k;l++){
  unordered_set<int>done;
  vector<int>v,w={0};go(k,l,v,w,done);
  assert(done.size()==(l==3?97155:l==2?10795:l==1?255:1));
 }
 assert(total==899);
}
