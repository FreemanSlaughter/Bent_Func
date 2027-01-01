// This adapts check_bal10.cpp and check_six10.cpp to the weight-268 normal form.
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
int m(int a,int W){
 assert(W==2);int v=-2;
 for(int i:vector<int>{4,4,2}){
 v+=(i<0?-1:1)*((cnt(a&((1<<abs(i))-1))+1)/2);a>>=abs(i);}
 return v;
}
int M[10];vector<int> good;
void setup(int W,int seed){
 memset(B,0,sizeof B);memset(E,0,sizeof E);memset(Q,0,sizeof Q);
 for(int i=0;i<10;i++)M[i]=1<<i;
 mt19937 rng(seed);
 if(seed)for(int i=0;i<200;i++){int a=rng()%10,b=rng()%10;if(a!=b)M[a]^=M[b];}
 for(int a=0;a<1024;a++){
  int b=0;for(int i=0;i<10;i++)if(a>>i&1)b^=M[i];
  int f=m(b,W),v=(f+4)%4,r=1-2*(v&1),j=(v==0||v==3);
  U bit=1ull<<(a&63);
  if(j)B[a>>6]|=bit;if((r*(1-4*j)-(2*f-3))/8%2)E[a>>6]|=bit;if(v&1)Q[a>>6]|=bit;
 }
 for(int i=0;i<16;i++)for(int j=0;j<128;j++)msk[i][j]=s(B[i]&aff[j]);
}

void test(int W,int seed,int budget){
 setup(W,seed);map<int,int> freq;int N=0;
 for(int g=0;g<32768;g++){
  U u=0,h=0;
  for(int a=g;a;a&=a-1){U v=x2[__builtin_ctz(a)];h^=u&v;u^=v;}
  int tot=0;
  for(int i=0;i<16;i++){
   int r=s(E[i]^(B[i]&u)^h^(Q[i]&u));int low=100;
   for(int a=0;a<128;a++){int z=D[r^msk[i][a]];low=min(low,z);}
   tot+=low;
  }
  freq[tot]++;if(tot<=budget)good.push_back(g),N++;
 }
 cout<<W<<" "<<seed<<" through "<<budget<<" "<<N<<" low ";int z=0;
 for(auto [a,b]:freq){if(z++>=10)break;cout<<a<<":"<<b<<" ";}cout<<endl;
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
}pro[30];
bool ok[32768];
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
vector<U> search(int W,int seed,int cap){
 good.clear();fill(ok,ok+32768,false);test(W,seed,cap);
 for(int i:good)ok[i]=true;
 int trials=0;
 System S;
 mt19937 g(123456);
 for(int k=0;k<30;k++){
   int n[10],idx[10];iota(idx,idx+10,0);
   for(int t=0;t<100;t++){
    int a=g()%10,b=g()%10;
    auto group=[&](int i){return W==1?(i<6?0:i/2):W==2?(i/4):0;};
    if(group(a)==group(b))swap(idx[a],idx[b]);
   }
   for(int i=0;i<10;i++){n[i]=0;for(int j=0;j<10;j++)if(M[i]>>j&1)n[i]^=1<<idx[j];}
   pro[k].init(n);
   if(k<3){
    for(int i=0;i<15;i++)S.add(pro[k].vec[i],1ull<<(k*15+i));
    if(k==2&&S.rank<42 && ++trials<100){k=-1;S=System{};}
   }
 }
 int dep=S.d;
 cout<<"rank "<<S.rank<<endl;assert(dep==3);
 for(int i=0,k=45;i<45;i++)if(!S.piv[i])S.add(1ull<<i,1ull<<k++);
 vector<vector<U>> third(1<<dep);
 for(int c:good)for(int i=0;i<(1<<dep);i++){
   U a=(U(c)<<30)^(U(i)<<45);third[S.code(a)].push_back(S.invert(a));
 }
 long long counts[31]={};vector<U> rem;
 for(int a:good)for(int b:good){
   U z=a^(b<<15),x=S.invert(z);
   for(U y:third[S.code(z)]){
     U p=x^y;int j=3;
     assert(pro[0].get(p)==a && pro[1].get(p)==b && ok[pro[2].get(p)]);
     while(j<30&&ok[pro[j].get(p)])j++;
     counts[j]++;
     if(j==30)rem.push_back(p);
   }
 }
 for(auto v:counts)cout<<v<<" ";cout<<endl;
 cout<<"remain "<<rem.size()<<endl;
 return rem;
}

// A six-flat adds its restricted degree-four coefficient to each syndrome.
vector<int> allow[40];
void flats(){
 int n[4]={1,16,256,512};
 const int seed=2,limit=12;
 setup(2,seed);
  U h=~0ull;
  for(int j:n){
    int v=0;for(int i=0;i<6;i++)v|=__builtin_parity(M[i]&j)<<i;
    h&=aff[v];
  }
  int dt=s(h),low=100;allow[seed].clear();
  for(int g=0;g<32768;g++){
   U u=0,f=0;
   for(int a=g;a;a&=a-1){U v=x2[__builtin_ctz(a)];f^=u&v;u^=v;}
   int z=0;
   for(int i=0;i<16&&z<=limit;i++){
    int r=s(E[i]^(B[i]&u)^f^(Q[i]&u))^dt;
    int l=100;
    for(int a=0;a<128;a++)l=min(l,int(D[r^msk[i][a]]));
    z+=l;
   }
   if(z<=limit)allow[seed].push_back(g);
  }
 cout<<"six-flat test survivors "<<allow[seed].size()<<endl;
 assert(allow[seed].empty());
}
// Rank of the order-three moment matrix gives a support lower bound.
using b=bitset<1024>;b mon[1024],EE,BB,QQ;int ci[1024],ls[176],n;
using row=bitset<176>;
int rk(b S,int bound){
 b a=S;for(int i=1;i<1024;i*=2)a^=(a>>i)&~mon[i];
 row g[176];int r=0;
 for(int j=0;j<176;j++){
  row c;
  for(int k=0;k<176;k++)if(a[ls[j]|ls[k]])c.set(k);
  while(c.any()){
   int i=c._Find_first();
   if(g[i].none()){g[i]=c;r++;break;}
   c^=g[i];
  }
  if(r>bound)return 1000;
 }
 return r;
}
void run(int w,int bd,const vector<U>& candidates){

 for(int i=0;i<1024;i++){
  int v=m(i,w),q=(v+4)%4;BB[i]=q==0||q==3;QQ[i]=q&1;
  EE[i]=((1-2*(q&1))*(1-4*int(BB[i]))-(2*v-3))/8%2;
 }
 int ct=0;
 for(U a:candidates){
  b G,H;int k=0;
  for(int i=0;i<10;i++)for(int j=0;j<i;j++)if((a>>k++)&1){
    b v=mon[(1<<i)|(1<<j)];H^=G&v;G^=v;
  }
  for(int i=0;i<2048;i++){
    b Y=G;for(int j=0;j<10;j++)if(i>>j&1)Y^=mon[1<<j];
    if(i>>10)Y.flip();
    int r=rk((Y&BB)^EE^(G&QQ)^H,bd);
    if(r<=bd)ct++,cout<<"pass "<<(536)<<" "<<a<<" "<<i<<" h "<<(BB^Y).count()<<" rk "<<r<<endl;
  }
 }
 cout<<"survivors "<<ct<<endl;assert(ct==4);
}
// Enumerate every affine six-flat with at least 50 points in J.
namespace six {
void fw(int *p,int n){
 for(int b=1;b<n;b*=2)for(int i=0;i<n;i+=2*b)for(int j=i;j<i+b;++j){
  int x=p[j],y=p[j+b];p[j]=x+y;p[j+b]=x-y;
 }
}

void verify(){
 int H[1024],ct=0; long long nsub=0;
 for(int i=0;i<1024;i++)H[i]=((m(i,2)+9)&3)<2;
 fw(H,1024);assert(H[0]==268);
 for(int k=15;k<1024;k++)if(__builtin_popcount(k)==4){
  vector<int> a[4];int m=0;
  for(int bit=1;bit<1024;bit*=2)if(k&bit){
   int low=(bit-1)&~k;
   for(int b=low;;b=(b-1)&low){a[m].push_back(bit+b);if(!b)break;}
   m++;
  }
  for(int p:a[0])for(int q:a[1])for(int r:a[2])for(int s:a[3]){
   int t[16]={0,p,q,p^q,r,p^r,q^r,p^q^r};
   for(int i=0;i<8;++i)t[8+i]=s^t[i];
   ++nsub;

   int a[16],sum=0;
   for(int l=0;l<16;l++)sum+=abs(a[l]=H[t[l]]);
   if(sum<16*50)continue;
   fw(a,16);
   for(int b=0;b<16;b++)if(a[b]>=16*50){
    assert(a[b]==16*50 && b==0);
    assert(p==1||p==2||p==4||p==8||p==15);
    assert(q==16||q==32||q==64||q==128||q==240);
    assert(r==256 && s==512);
    ct++;
   }
  }
 }
 assert(nsub==53743987 && ct==25);
 cout<<"six-flat maximum 50 attained "<<ct<<" times"<<endl;
}
}
int main(){
 for(int i=0;i<1024;i++){
  if(cnt(i)<=3)ls[n++]=i;
  for(int j=0;j<1024;j++)if((j&i)==i)mon[i].set(j);
 }
 six::verify();init();flats();run(2,30,search(2,6,30));

}
