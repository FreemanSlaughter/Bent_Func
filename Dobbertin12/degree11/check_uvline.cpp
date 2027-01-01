// Companion to check_uvline.py. Compile with -O3 -std=c++17.
#include<bits/stdc++.h>
// The upstream main relies on implicit return zero. It is renamed and never called.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main original_main
#include "check_balvar8.cpp"
#undef main
#pragma GCC diagnostic pop
namespace detail_uv {
using namespace std;
using U=uint64_t;
constexpr int N=(1<<21);
int n2[128],n3[128],ms[35],m2[21];char rank2[N];
int wt(int n){return __builtin_popcount(n);}
int rankm(int n){
 int M[7]={},p[7]={},s=0;
 while(n){
  int k=m2[__builtin_ctz(n)],a=__builtin_ctz(k),b=__builtin_ctz(k^(1<<a));
  M[a]|=1<<b;M[b]|=1<<a;n&=n-1;
 }
 for(int a:M)while(a){
   int &b=p[__builtin_ctz(a)];
   if(!b){b=a;s++;break;}
   a^=b;
 }
 return s/2;
}
int q;U C;
U wedge(int a,int b){
 U ans=0;for(;a;a&=a-1)for(int x=b;x;x&=x-1){
  int p=m2[__builtin_ctz(a)],r=m2[__builtin_ctz(x)];
  if(!(p&r))ans^=1ULL<<n3[127^p^r];
 }
 return ans;
}
struct Lin {
 int l[1024],h[2048];
 Lin(int t){
  int s[21]={};
  for(int i=0;i<21;i++){
   int k=m2[i],a=k&-k,b=k^a;
   auto tr=[t](int b){int o=b==64?0:b&85?b*2:b/2;return (t&o)?b^t:b;};
   // t=1..63 transvection. For t=64, z+=1
   int u=t==64?(a==64?a^1:a):tr(a),v=t==64?(b==64?b^1:b):tr(b);
   for(int x=u;x;x&=x-1)for(int y=v;y;y&=y-1){
    int pair=(x&-x)^(y&-y);if(pair)s[i]^=1<<n2[pair];
   }
  }
  l[0]=h[0]=0;
  for(int i=1;i<1024;i++)l[i]=l[i&(i-1)]^s[__builtin_ctz(i)];
  for(int i=1;i<2048;i++)h[i]=h[i&(i-1)]^s[__builtin_ctz(i)+10];
 }
 int operator()(int x)const{return l[x&1023]^h[x>>10];}
};
vector<int> reps(){
 vector<Lin> g;
 for(int i:{1,2,4,8,16,32,5,20,21,64}){g.emplace_back(i);assert(g.back()(q)==q);}
 vector<int> r,st;vector<char> seen(N);
 for(int i=0;i<N;i++)if(!seen[i]){
  r.push_back(i);st.push_back(i);seen[i]=1;
  while(!st.empty()){
   int t=st.back();st.pop_back();
   for(auto &u:g){int j=u(t);if(!seen[j]){st.push_back(j);seen[j]=1;}}
  }
 }
 return r;
}
struct Contract{
 int m[3][4096];
 Contract(int t){
  int e[36]={};
  for(int i=0;i<35;i++)for(int j=ms[i]&t;j;j&=j-1)e[i]^=1<<n2[ms[i]^(j&-j)];
  for(int k=0;k<3;k++){
   m[k][0]=0;for(int i=1;i<4096;i++)m[k][i]=m[k][i&(i-1)]^e[12*k+__builtin_ctz(i)];
  }
 }
 int operator()(U t)const{return m[0][t&4095]^m[1][(t>>12)&4095]^m[2][t>>24];}
};
vector<Contract> ct;
int w(U x){
 if(!x)return 0;int t=0;
 for(auto&a:ct){t=max(t,int(rank2[a(x)]));if(t==3)return 3;}
 return t;
}
int pr(int s){return rank2[s]*4+rank2[s^q];}
U lo[1024],hi[2048];
array<int,4> ww[1<<12];
void build(){
 int a=0,b=0;
 for(int i=1;i<128;i++){
  if(wt(i)==2){n2[i]=a;m2[a++]=i;}
  if(wt(i)==3){n3[i]=b;ms[b++]=i;}
 }
 for(int p:{3,12,48}){C^=wedge(q,1<<n2[p]);q|=1<<n2[p];}
 for(int i=0;i<N;i++)rank2[i]=rankm(i);
 auto R=reps();assert(R.size()==23);
 for(int i=1;i<=127;i++)ct.emplace_back(i);
 for(auto &x:ww)x.fill(INT_MAX);

 for(int P:R){
  for(int i=0;i<1024;i++)lo[i]=wedge(P,i);
  for(int i=0;i<2048;i++)hi[i]=wedge(P,i<<10);
  for(int x=0;x<N;x++){
   auto &y=ww[256*pr(P)+16*pr(x)+pr(P^x)];
   U B=lo[x&1023]^hi[x>>10];int a=w(B),b=w(B^C);
   y[a]=min(y[a],b);
  }
 }
 for(int x=0;x<4096;x++)for(int a=0;a<4;a++)if(ww[x][a]!=INT_MAX)
   cout<<(x>>8)<<" "<<(x>>4&15)<<" "<<(x&15)<<" "<<a<<" "<<ww[x][a]<<"\n";
}
}
void lines(int a) {
 if(a<8) {
  for(auto p:V) {
   R[a]=p;
   bool good=true;
   for(int b=1;b<a;b++)if((a^b)<b&&!ok(a,b,a^b))good=false;
   if(good)lines(a+1);
  }
  return;
 }
 init();
 for(auto [j,k]:vector<pair<int,int>>{{0,1},{1,1},{1,2}}){
  int jc=17<<j,fc=17<<k;
  int jb=jbound(jc),fb=fbound(fc);
  if(jb+fb+jfurther(jc)+puv(fc&15)>3128*18)continue;
  cout<<"row "<<j<<" "<<k<<" "<<jb<<" "<<fb;
  for(int i=1;i<=7;i++)cout<<" "<<code(i);
  cout<<"\n";
 }
}
int main(){
 detail_uv::build();
 d=1;r=3;n=128;w=16;R[0]={0,3};
 for(int i=0;i<=3;i++)for(int k=0;k<=3;k++)if(tri(i,k,3))V.push_back({i,k});
 lines(1);
}
