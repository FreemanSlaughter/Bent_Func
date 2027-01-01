// This adapts check_bal10.cpp and check_six10.cpp to the weight-280 normal forms.
#include<bits/stdc++.h>
using namespace std;
using U=unsigned long long;int cnt(int a){return __builtin_popcount(a);}
unsigned char D[1<<22];int C[64]; U x[6],x2[16],aff[128];
// Syndrome consists of the 22 moments through degree two.
int s(U b){int a=0; while(b){a^=C[__builtin_ctzll(b)];b&=b-1;}return a;}
// Breadth-first search of the syndrome space for RM(3,6).
void init(){
 for(int i=0;i<64;i++){
  int k=0;for(int j=0;j<64;j++)if(cnt(j)<=2)C[i]|=(((i&j)==j)<<k++);
  for(int j=0;j<6;j++)if(i>>j&1)x[j]|=1ull<<i;
  for(int j=0;j<128;j++)if(cnt((i|64)&j)&1)aff[j]|=1ull<<i;
 }
 int k=0;
 for(int i=0;i<6;i++)for(int j=0;j<i;j++)x2[k++]=x[i]&x[j];
 vector<int> q;q.push_back(0);D[0]=1;
 for(int i=0;i<(int)q.size();i++){
   int a=q[i];
   for(int c:C)if(!D[a^c]){D[a^c]=D[a]+1;q.push_back(a^c);}
 }
 assert(q.size()==1<<22);
 for(auto &d:D)d--;
}
U B[16],E[16],Q[16];int msk[16][128];



#include "model280.hpp"
int f0[1024];
int M[10];
void init_m(int W){
 for(int x=0;x<1024;x++) f0[x]=(1-2*q280(x))*(1-4*B280(W,x));
 for(int i=1;i<1024;i*=2)for(int j=0;j<1024;j++)if(j&i)f0[j]-=f0[j^i];
 for(int i=0;i<1024;i++){
   if(cnt(i)>=5)assert(f0[i]%8==0);
   f0[i]=(cnt(i)>=5)&&(f0[i]/8%2);
 }
 for(int i=1;i<1024;i*=2)for(int j=0;j<1024;j++)if(j&i)f0[j]^=f0[j^i];
}
void setup(int W){
 memset(B,0,sizeof B);memset(E,0,sizeof E);memset(Q,0,sizeof Q);
 bitset<1024> images;
 for(int a=0;a<1024;a++){
  int b=0;for(int i=0;i<10;i++)if(a>>i&1)b^=M[i];
  assert(!images[b]);images.set(b);
  U bit=1ull<<(a&63);
  if(B280(W,b))B[a>>6]|=bit;
  if(f0[b])E[a>>6]|=bit;
  if(q280(b))Q[a>>6]|=bit;
 }
 for(int i=0;i<16;i++)for(int j=0;j<128;j++)msk[i][j]=s(B[i]&aff[j]);
}
vector<int> good[8];
int idx;
void arbitraryShift(int W,int cap){
 setup(W);
 int bits=0;
 for(int i=0,k=0;i<64;i++)if(cnt(i)<=2){
   if(cnt(i)<=1)bits|=1<<k;
   k++;
 }
 auto point=[&](int z){
    int p=0;
    for(int k=0;k<6;k++)if(z&(C[1<<k]&bits&~1))p|=1<<k;
    return p;
 };
 vector<int> seen(1<<22),freq(1<<22);
 int tested=0,ct=0;
 for(int g=0;g<32768;g++){
   U u=0,h=0;
   for(int a=g;a;a&=a-1){U v=x2[__builtin_ctz(a)];h^=u&v;u^=v;}
   int r[16];
   vector<int> touched, candidates;
   for(int i=0;i<16;i++){
     r[i]=s(E[i]^(B[i]&u)^h^(Q[i]&u));
     for(int a=0;a<128;a++){
       int x=r[i]^msk[i][a],d=0;
       if(x&1)d=x^C[point(x)];
       else if((x&bits)==0)d=x;
       else continue;
       assert(!(d&bits));
       if(seen[d]!=16*g+i+1){
          seen[d]=16*g+i+1;
          if(++freq[d]==(32-cap)/2)candidates.push_back(d);
          touched.push_back(d);
       }
     }
   }
   for(int dt:candidates){
    int tot=0;tested++;
    for(int i=0;i<16&&tot<=cap;i++){
      int low=64;
      for(int a=0;a<128;a++)low=min(low,int(D[r[i]^msk[i][a]^dt]));
      tot+=low;
    }
    if(tot<=cap){ct++;good[idx].push_back(g);break;}
   }
   for(int dt:touched)freq[dt]=0;
 }
 cout<<"Class "<<W<<" cap "<<cap<<" tested "<<tested<<" kept "<<ct<<endl;
}

using Mat=array<U,15>;
struct Proj{
 Mat vec;
 U tab[3][32768];
 int get(U a){return tab[0][a&32767]^tab[1][(a>>15)&32767]^tab[2][a>>30];}
 void init(int M[10]){
  int k=0;
  for(int i=0;i<6;i++)for(int j=0;j<i;j++){
   U v=0;int d=0;
   for(int a=0;a<10;a++)for(int b=0;b<a;b++)
    v|=U((((M[i]>>a)&(M[j]>>b))^((M[i]>>b)&(M[j]>>a)))&1)<<d++;
   vec[k++]=v;
  }
  for(int l=0;l<3;l++)for(int a=1;a<32768;a++){
    int q=15*l+__builtin_ctz(a);
    U v=0;for(int k=0;k<15;k++)v|=((vec[k]>>q)&1)<<k;
    tab[l][a]=tab[l][a&(a-1)]^v;
  }
 }
}pro[8];
bool ok[8][32768];
int hi(U a){return 63-__builtin_clzll(a);}
// Eliminate the first 45 projection equations with symbolic right sides.
struct System{
 U piv[45]={},rhs[45]={},rel[45]={};int rank=0,d=0;
 void add(U x,U v){
  while(x&&piv[hi(x)])v^=rhs[hi(x)],x^=piv[hi(x)];
  if(!x){rel[d++]=v;return;}
  int i=hi(x);piv[i]=x;rhs[i]=v;rank++;
 }
 U invert(U y){
  U x=0;
  for(int i=0;i<45;i++)x|=U(__builtin_parityll((y&rhs[i])^(x&piv[i])))<<i;
  return x;
 }
 int code(U y){int c=0;for(int i=0;i<d;i++)c|=__builtin_parityll(y&rel[i])<<i;return c;}
};

// The high 15 binary moments vary independently in this relaxation.
void checkC(int model,int limit){
 init_m(model);setup(model);
 int vals[16],shifts[32768]={};
 for(int i=0;i<16;i++)vals[i]=s(E[i]);
 int best=1024;
 for(int i=0;i<32768;i++){
  if(i){
   int t=__builtin_ctz(i);
   int at=0;
   for(int mask=0;mask<64;mask++)if(cnt(mask)<=2){
    if(cnt(mask)==2&&t--==0){shifts[i]=shifts[i&(i-1)]^(1<<at);break;}
    at++;
   }
  }
  int tot=0;
  for(int j=0;j<16;j++)tot+=D[vals[j]^shifts[i]];
  best=min(best,tot);
 }
 cout<<"Model "<<model<<" C lower bound "<<best<<endl;
 assert(best>=limit);
}
int main(){
 int W=3,cap=22;
 init();init_m(W);
 mt19937 gen(998);System S;
 for(int k=0;k<8;k++){
   for(int i=0;i<10;i++)M[i]=1<<i;
   for(int i=0;i<128;i++){int a=gen()%10,b=gen()%10;if(a!=b)M[a]^=M[b];}
   if(k==0){checkC(1,42);checkC(3,20);}
   if(k==1){checkC(2,42);init_m(3);}
   int id[]={0,3,4,5,6};
   auto p=find(id,id+5,k);if(p==id+5)continue;
   idx=p-id;
   arbitraryShift(W,cap);
   for(int i:good[idx])ok[idx][i]=true;
   pro[idx].init(M);
   if(idx<3)for(int i=0;i<15;i++)S.add(pro[idx].vec[i],1ull<<(idx*15+i));
 }
 int dep=S.d;
 cout<<"rank "<<S.rank<<endl;assert(dep==3);
 for(int i=0,k=45;i<45;i++)if(!S.piv[i])S.add(1ull<<i,1ull<<k++);
 vector<vector<U>> third(1<<dep);
 for(int c:good[2])for(int i=0;i<(1<<dep);i++){
   U a=(U(c)<<30)^(U(i)<<45);third[S.code(a)].push_back(S.invert(a));
 }
 long long counts[6]={};vector<U> rem;
 for(int a:good[0])for(int b:good[1]){
   U z=a^(b<<15),x=S.invert(z);
   for(U y:third[S.code(z)]){
     U p=x^y;int j=3;
     assert(pro[0].get(p)==a && pro[1].get(p)==b && ok[2][pro[2].get(p)]);
     while(j<5&&ok[j][pro[j].get(p)])j++;
     counts[j]++;
     if(j==5)rem.push_back(p);
   }
 }
 cout<<"Elimination counts";for(auto v:counts)cout<<" "<<v;
 cout<<endl;
 cout<<"remain "<<rem.size()<<endl;

 assert(rem.size()==2);
 for(U a:rem){
  int W[1024];
  for(int i=0;i<1024;i++){
   int k=0,u=0;for(int t=0;t<10;t++)for(int j=0;j<t;j++)u^=(a>>k++)&(i>>t)&(i>>j)&1;
   W[i]=1-2*(B280(3,i)^u);
  }
  auto fw=[](int *p){for(int i=1;i<1024;i*=2)for(int j=0;j<1024;j++)if(!(i&j)){
   int u=p[j],v=p[j^i];p[j]=u+v;p[j^i]=u-v;
  }};
  fw(W);int l1=0;for(int i:W)l1+=abs(i);
  assert(l1==16864);
  cout<<a<<" l1 "<<l1<<endl;
 }
}
