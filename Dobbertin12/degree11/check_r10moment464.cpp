// Moment comparison for the 464 normal form. See r10moment464.md.
// g++ -std=c++17 -O3 -march=native check_r10moment464.cpp -o check
// ./check > results
#include<bits/stdc++.h>
using namespace std;
namespace graph {
using namespace std;
using U=uint64_t;
inline int cnt(int a){return __builtin_popcount(a);}
inline int first(int a){return __builtin_ctz(a);}
inline int bit(int i){return 1<<i;}
long long num[13];
int g[12],pop[1024];
U code(int n){U v=0;for(int i=0;i<n;i++)v|=U(g[i]&(bit(i)-1))<<(i*(i-1)/2);return v;}
vector<U> G;
void keep(U a){G.push_back(a);}

void finish(){
 int e=0;
 for(int i=0;i<10;i++){g[i]&=1023;if(cnt(g[i])&1)e|=bit(i),g[i]|=1024;}
 g[10]=e;g[11]=0;
 // The pair {10,11} must have maximum score under all relabelings.
 int base=cnt(e);
 for(int i=0;i<11;i++)for(int j=0;j<i;j++){
  int c=cnt(g[i]^g[j]);
  if(((g[i]>>j&1)?12-c:c)>base)return;
 }
 unsigned long long scores[12]={};
 for(int i=0;i<12;i++)for(int j=0;j<i;j++){
  int c=cnt(g[i]^g[j]);
  if(g[i]>>j&1)c=12-c;
  scores[i]+=1ull<<(2*c);scores[j]+=1ull<<(2*c);
 }
 U pairscore=scores[10]+scores[11];
 for(int i=0;i<12;i++)for(int j=0;j<i;j++){
  if(scores[i]+scores[j]<=pairscore)continue;
  int c=cnt(g[i]^g[j]);
  if(g[i]>>j&1)c=12-c;
  if(c==base)return;
 }
 keep(code(10));
}
unsigned weight(int v,int n){
 unsigned s=0;
 for(int x=g[v]&((1<<n)-1);x;x&=x-1)s+=1u<<(3*cnt(g[first(x)]&((1<<n)-1)));
 return s;
}
void gen(int n){
 num[n]++;
 if(n==10){
  finish();return;
 }
 int d[10],mn=n,mask=0,earlier[10]={};
 for(int i=0;i<n;i++){
  d[i]=cnt(g[i]);mn=min(mn,d[i]);
  for(int j=0;j<i;j++)if(!((g[i]^g[j])&~(bit(i)|bit(j))))earlier[i]|=bit(j);
 }
 for(int i=0;i<n;i++)if(d[i]==mn)mask|=bit(i);
 for(int z=0;z<bit(n);z++){
  int w=pop[z];
  if(w>mn+1||(w==mn+1&&(z&mask)!=mask))continue;
  bool ok=true;
  for(int v=z;v;v&=v-1)if(earlier[first(v)]&~z){ok=false;break;}
  if(!ok)continue;
  g[n]=z;
  for(int i=0;i<n;i++)g[i]|=((z>>i)&1)<<n;
  if(w>=mn){
   auto h=weight(n,n+1);
   for(int i=0;i<n;i++)if(cnt(g[i])==w&&weight(i,n+1)>h){ok=false;break;}
  }
  if(ok)gen(n+1);
  for(int i=0;i<n;i++)g[i]&=bit(n)-1;
 }
}

U canonical(U p){
 int G[12]={},e=0;
 for(int i=0,k=0;i<10;i++)for(int j=0;j<i;j++)if(p>>(k++)&1)G[i]|=bit(j),G[j]|=bit(i),e^=bit(i)|bit(j);
 for(int i=0;i<10;i++)if(e>>i&1)G[i]|=1024;
 G[10]=e;
 U best=UINT64_MAX;
 for(int b=0;b<12;++b){
  unsigned H[12];U color[12],v[12],order[11];
  for(int i=0;i<12;i++){
   int c=G[b]^G[i];
   H[i]=(G[b]>>i&1)?(4095^c):c;
   color[i]=1ull<<(cnt(H[i])*4);
  }
  for(int k=0;k<2;k++){
   for(int i=0;i<12;i++){
    U r=color[i]*0x9e3779b97f4a7c15ull;
    for(int a=H[i];a;a&=a-1)r+=color[first(a)];
    v[i]=r^(r>>31);
   }
   memcpy(color,v,sizeof(v));
  }
  int n=0;
  for(int i=0;i<12;i++)if(i!=b){
   U r=(color[i]<<4)+i;
   int k=n++;
   while(k&&order[k-1]>r)order[k]=order[k-1],k--;
   order[k]=r;
  }
  U a=0;
  for(int i=0,k=0;i<10;i++)for(int j=0;j<i;j++)a|=U(H[order[i]&15]>>(order[j]&15)&1)<<(k++);
  best=min(best,a);
 }
 return best;
}

vector<U> enumerate(){
 for(int i=0;i<1024;++i)pop[i]=cnt(i);
 gen(0);
 cout<<"Generated "<<num[10]<<endl;
 sort(G.begin(),G.end());G.erase(unique(G.begin(),G.end()),G.end());
 cout<<"Pair screen "<<G.size()<<endl;
 assert(G.size()==2202645);
 for(auto &p:G)p=canonical(p);
 sort(G.begin(),G.end());G.erase(unique(G.begin(),G.end()),G.end());
 cout<<"Relabeled "<<G.size()<<endl;
 assert(G.size()==194369);
 return G;
}
}
using namespace std;
using U=uint64_t;
using bits=bitset<1024>;
bits m[1024],E,B,Q,L[12];
int M[176],l2[45];
inline int first(U p){return __builtin_ctzll(p);}
inline U low(U p){return p&-p;}
inline bool par(U p){return __builtin_parityll(p);}
bits moment(bits a){
 for(int i=1;i<1024;i*=2)a^=(a>>i)&~m[i];return a;
}
void init(){
 int n=0,j=0;
 for(int k=0;k<=3;k++)for(int p=0;p<1024;p++)if(__builtin_popcount(p)==k){
  M[n++]=p;if(k==2)l2[j++]=p;
 }
 for(int x=0;x<1024;++x){
  int w=(__builtin_popcount(x)+1)/2;
  E[x]=w%5==0;B[x]=(w%4<2);Q[x]=1-(w&1);
  for(int a=0;a<1024;a++)m[a][x]=(a&x)==a;
 }
 assert(B.count()==232&&E.count()==12&&n==176&&j==45);
 for(int i=0;i<11;i++)L[i]=moment(B&m[i==10?0:1<<i]);

}
bits word(U p){
 bits a,h;
 for(;p;p&=p-1){
  auto &v=m[l2[first(p)]];
  h^=a&v;a^=v;
 }
 return moment(E^(a&B)^(Q&a)^h);
}

void check(U p,int l){
 bits a,h,u;
 for(U z=p;z;z&=z-1){
  auto b=m[l2[first(z)]];
  h^=a&b;a^=b;
 }
 u=a;
 for(int z=l;z;z&=z-1)u^=m[first(z)==10?0:1<<first(z)];
 bits s=E^(u&B)^(Q&a)^h;
 assert(moment(s)==[&]{bits f=word(p);for(int z=l;z;z&=z-1)f^=L[first(z)];return f;}());
 for(int k=3;k>=0;k--){
  bits R;
  for(int i=0;i<176;i++){
   int b=M[i];
   if(__builtin_popcount(b)!=k)continue;
   bits p=s;
   for(int z=b;z;z&=z-1)p^=p>>(z&-z);
   int n=0;
   for(int c=1023^b;;c=(c-1)&(1023^b)){
    n+=p[c];if(!c)break;
   }
   if(n>60&&n+60<(1024>>k))return;
   if(n>60)R^=m[b];
  }
  s^=R;
 }
 if(s.count()<=60)cout<<"decoded "<<p<<" "<<l<<" "<<s.count()<<" h "<<(u^B).count()<<endl;
}

using row=uint32_t;
constexpr int d=16;
U base[12][d];
bool inner[12][d][d];
int Z[d];
void setup(){
 init();
 mt19937 rng(106);
 int a[120];iota(a,a+120,0);
 for(int i=0;i<d;i++)swap(a[i],a[i+rng()%(120-i)]),Z[i]=M[56+a[i]];
 for(int k=1;k<=11;k++)for(int i=0;i<d;i++){
  for(int j=0;j<56;j++)base[k][i]|=U(L[k-1][Z[i]|M[j]])<<j;
  for(int j=0;j<d;j++)inner[k][i][j]=L[k-1][Z[i]|Z[j]];
 }
}
int inv(bits s,U *R,U *W){
 U A[56],P[56]={},T[56]={},I=0;int k=0;
 for(int i=0;i<56;i++){
  U a=0,b=1ull<<i;
  for(int j=0;j<56;j++)a|=U(s[M[i]|M[j]])<<j;
  A[i]=a;
  while(a){
   int l=first(a);
   if(!P[l]){P[l]=a;T[l]=b;I|=1ull<<i;break;}
   a^=P[l];b^=T[l];
  }
  if(!a)R[k++]=b;
 }
 U B[56];
 for(int i=0;i<56;i++){
  bool b=I>>i&1;
  B[i]=b?A[i]&I:1ull<<i;W[i]=U(b)<<i;
 }
 for(int i=0;i<56;i++){
  if(!(B[i]>>i&1)){
   int j=i+1;while(j<56&&!(B[j]>>i&1))j++;assert(j<56);
   swap(B[i],B[j]);swap(W[i],W[j]);
  }
  for(int j=0;j<56;j++)if(j!=i&&(B[j]>>i&1))B[j]^=B[i],W[j]^=W[i];
 }
 return k;
}
long long extra=0;
int rk(bits s,int a,int stop,int n=176){
 bitset<176> v[176];
 int r=0;
 for(int j=0;j<n;j++){
  bitset<176> c;
  for(int k=0;k<176;k++)if(s[M[j]|M[k]])c.set(k);
  while(c.any()){
   int i=c._Find_first();
   if(v[i].none()){v[i]=c;r++;break;}
   c^=v[i];
  }
  if(r>stop)return 999;
 }
 return r;
}
int small[57],slow[57];
void test(U p){
 bits s=word(p);U R[56],W[56];
 int k=inv(s,R,W);
 if(k>=32){
  for(int n=0;n<2048;n++){
   bits a=s;for(int z=n;z;z&=z-1)a^=L[first(z)];
   int r=rk(a,0,24,56);
   if(r<=24)cout<<"tiny "<<p<<" "<<n<<" "<<r<<endl;
  }
 }
 if(k>16){
  for(int n=0;n<2048;n++){
   bits a=s;for(int z=n;z;z&=z-1)a^=L[first(z)];
   int r=rk(a,0,60);
   if(r<=60)check(p,n);
  }
  return;
 }
 using Mat=array<row,32>;
 Mat Mz[12][12]={};
 U data[7][256];
 for(int i=0;i<7;i++){
  data[i][0]=0;
  for(int z=1;z<256;z++)data[i][z]=data[i][z&(z-1)]^W[8*i+first(z)];
 }
 for(int i=0;i<d;i++){
  U a=0;
  for(int j=0;j<56;j++)a|=U(s[Z[i]|M[j]])<<j;
  base[0][i]=a;
  for(int j=0;j<d;j++)inner[0][i][j]=s[Z[i]|Z[j]];
 }
 for(int a=0;a<12;a++)for(int i=0;i<d;i++){
  U w=0,x=base[a][i];
  for(int t=0;t<7;t++)w^=data[t][x>>(8*t)&255];
  for(int h=0;h<k;h++)if(par(R[h]&x))Mz[a][a][h]|=1u<<i,Mz[a][a][k+i]|=1u<<(h+d);
  for(int j=0;j<d;j++)Mz[a][a][k+i]|=row(inner[a][i][j]^par(w&base[a][j]))<<j;
  for(int b=0;b<a;b++){
   row e=0;
   for(int j=0;j<d;j++){
    bool z=par(w&base[b][j]);
    e|=row(z)<<j;
    Mz[a][b][k+j]^=row(z)<<i;
   }
   Mz[a][b][k+i]^=e;
  }
 }
 // Generate all projected matrices. Constant cross-terms join diagonal.
 static Mat out[2048];
 out[0]=Mz[0][0];
 for(int b=1;b<12;b++){
  Mat delta;
  for(int j=0;j<32;j++)delta[j]=Mz[b][b][j]^Mz[b][0][j];
  for(int i=0;i<(1<<(b-1));i++){
   int n=i^(i>>1);
   if(i)for(int j=0;j<32;j++)delta[j]^=Mz[b][first(i)+1][j];
   for(int j=0;j<32;j++)out[n+(1<<(b-1))][j]=out[n][j]^delta[j];
  }
 }
 for(int n=0;n<2048;n++){
  row piv[32]={};int r=0;
  for(int i=0;i<k+d;i++){
   row x=out[n][i];
   while(x){
    int b=first(x);
    if(!piv[b]){piv[b]=x;r++;break;}
    x^=piv[b];
   }
   if(r>4+k)break;
  }
  if(r<=4+k){
   ++extra;slow[k]++;
   bits a=s;for(int z=n;z;z&=z-1)a^=L[first(z)];
   int b=rk(a,0,60);
   assert(b>=56-k+r);
   if(b<=60)check(p,n);
  }
 }
}

int main(){
 auto data=graph::enumerate();
 setup();
 for(auto p:data)test(p);
 cout<<"Done"<<endl;
 return 0;
}
