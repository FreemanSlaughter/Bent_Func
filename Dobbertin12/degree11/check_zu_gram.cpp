#include<bits/stdc++.h>
using namespace std;
using U=unsigned;
using T=__uint128_t;
int bits(int x){return __builtin_popcount(x);}
int low(int x){return x&-x;}
int n(int x){return __builtin_ctz(x);}
int l(T x){return (uint64_t)x? __builtin_ctzll(x):64+__builtin_ctzll(x>>64);}
vector<int> two,four,six;
int id[256];
U mul[256][256],top[70][28],rows[28][8],q;
T C;
int compose(int a,int b){
 U v=0;
 for(int i=a;i;i-=low(i))for(int j=b;j;j-=low(j))if(low(i)!=low(j))v^=1u<<id[low(i)|low(j)];
 return v;
}
template<class V>int rankx(V *v,int h){
 V r[128]={};int m=0;
 for(int i=0;i<h;i++)for(V a=v[i];a;){
   auto& y=r[l(a)];
   if(y)a^=y;else{y=a;m++;break;}
 }
 return m;
}
int hr(U a){
 U v[8]={};
 for(;a;a&=a-1){int i=n(a);for(int j=0;j<8;j++)v[j]^=rows[i][j];}
 return rankx(v,8)/2;
}
int code(U a){return 10*hr(a)+hr(a^q);}
int pat(int a,int b,int c){
 if(a>b)swap(a,b);if(b>c)swap(b,c);if(a>b)swap(a,b);return 10000*a+100*b+c;
}
T mult(U a,U b){
 T t=0;
 for(int i=a;i;i&=i-1)for(int j=b;j;j&=j-1){
  int u=two[n(i)],v=two[n(j)];if(!(u&v))t^=T(1)<<id[u|v];
 }
 return t;
}
int gram(T f){
 U m[28]={};T a[8]={};
 for(T b=f;b;b&=b-1){
  int i=l(b);
  for(int j=0;j<28;j++)m[j]^=top[i][j];
  int s=255^four[i];
  for(int j=s;j;j-=low(j))a[n(j)]^=T(1)<<id[s^low(j)];
 }
 int d=rankx(a,8);
 return f?rankx(m,28)+2*(d+1):0;
}
int support(U k,T f){
 U a=0;
 for(T b=f;b;b&=b-1)for(int j=k;j;j&=j-1){
  int u=four[l(b)],v=two[n(j)];if(!(u&v))a^=1<<id[255^(u|v)];
 }
 return a?2*hr(a)+2:0;
}
void init(){
 int j=0;
 for(int i=1;i<=255;i++){
  if(bits(i)==2){id[i]=two.size();two.push_back(i);}
  if(bits(i)==3)id[i]=j++;
  if(bits(i)==4){id[i]=four.size();four.push_back(i);}
 }
 for(int i=0;i<28;i++){
  int a=two[i];
  rows[i][n(a)]=a^low(a);rows[i][n(a^low(a))]=low(a);
  for(int j=0;j<70;j++)if(!(a&four[j]))top[j][i]=1<<id[255^(four[j]|a)];
 }
 for(int i=0;i<8;i+=2){
  int t=3<<i;q^=1<<id[t];
  for(int j=0;j<i;j+=2)C^=T(1)<<id[t|3<<j];
 }
}
struct info{int d=40,y=40,v=100,ct=0;};
map<array<int,3>,info>L;

T gs(U a){
 T f=0;
 for(;a;a&=a-1)f^=mult(a&-a,a&(a-1));
 return f;
}
set<array<int,3>> needed;
void test(U P,U H){
 U K=P^q;
 int a=code(P),b=code(H),c=code(P^H);if(b>c)swap(b,c);
 if(!needed.count({a,b,c}))return;
 int tag=0;
 if(a==22&&b==24&&c==24){
   U A[16]={};
   for(int u=0;u<2;u++)for(U i=u?P:H;i;i&=i-1)
     for(int j=0;j<8;j++)A[j+8*u]^=rows[n(i)][j];
   tag=rankx(A,16);
   U G[16]={};
   for(int i=0;i<16;i++)for(int j=0;j<16;j++)if(bits(A[i]&(((A[j]&85)<<1)|((A[j]&170)>>1)))&1)G[i]|=1<<j;
   assert(tag>=4&&tag<=6);
   if(tag<6)assert(rankx(G,16)==4);
   if(tag==6){
    int a=0,b=0;
    for(U u:A)if(int z=u&240){
     if(!a)a=z;else if(a!=z)b=z;
    }
    assert(a&&b);
    U D=compose(a,b);
    assert(hr(H^D)==3&&hr(H^P^D)==3);
   }
 }
 auto& t=L[{100*tag+a,b,c}];
 T V=gs(P)^mult(P,H);
 int d=support(K,C^mult(q,H)), y=support(K,V);
 int v=min(gram(V),gram(V^mult(q,P)));
 t.d=min(t.d,d);t.y=min(t.y,y);t.v=min(t.v,v);t.ct++;
}
int sym(int x){return ((x&5)<<1)|((x&10)>>1);}
void split(){
 // cross-term orbits under transvections of the two four-spaces
 vector<int> p(65536);
 for(int t=0;t<65536;t++){
  p[t]=t;
  for(int l=1;l<16;l++)for(int b=0;b<2;b++){
    int w=0;
    for(int i=t;i;i&=i-1){
     int a=n(i)/4,c=n(i)%4;
     if(!b){if(sym(l)>>a&1)for(int z=l;z;z&=z-1)w^=1<<(4*n(z)+c);}
     else if(sym(l)>>c&1)w^=l<<(a*4);
    }
    w^=t;if(w>=t)continue;
    while(p[w]!=w)w=p[w];int j=t;while(p[j]!=j)j=p[j];
    p[max(j,w)]=min(j,w);
  }
 }
 U P=(1<<id[3])|(1<<id[12]);
 for(int i=0;i<65536;i++)if(i==p[i]){
   U H=0;for(int j=i;j;j&=j-1)H|=1<<id[(1<<(n(j)/4))|(16<<(n(j)%4))];
   for(int u=0;u<64;u++)for(int v=0;v<64;v++){
    U g=H;
    for(int j=0;j<6;j++){
     if(u>>j&1)g|=1<<id[two[j]];if(v>>j&1)g|=1<<id[two[j]<<4];
    }
    test(P,g);
   }
 }
}
vector<U> decomp;
void gen(int k, U H){
 if(k==4){
  int u=code(H);
   for(U a:decomp){
   test(a,H);
   test(q^a,H);
   if((u==23||u==24)&&code(a)==14)test(H,a);
   }return;
 }
 for(int i=1;i<=4-k;i++){
  U z=H;
  for(int j=k;j<k+i-1;j++)z|=1<<id[1<<(2*j)|1<<(2*j+3)];
  for(int v=0;v<1<<i;v++){
   U y=z;
   for(int j=0;j<i;j++)if(v>>j&1)y|=1<<id[(1<<(2*(k+i-1)))|(2<<(2*(k+j)))];
   gen(k+i,y);
  }
 }
}
int main(){
 int m,h,g;
 while(cin>>m>>h>>g)needed.insert({m,h,g});
 init();
 for(int i=1;i<256;i++)for(int j=i+1;j<256;j++)if((i^j)>j)decomp.push_back(compose(i,j));
 assert(decomp.size()==10795);
 decomp.push_back(0);
 gen(0,0);split();
 for(auto [k,t]:L)cout<<k[0]<<" "<<k[1]<<" "<<k[2]<<" "<<t.d<<" "<<t.y<<" "<<t.v<<" "<<t.ct<<"\n";
}
