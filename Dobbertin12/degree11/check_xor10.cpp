// Symmetric differences of two affine six-flats meeting in a four-flat.
#include <bits/stdc++.h>
using namespace std;
void fw(int *p,int n){
 for(int b=1;b<n;b*=2)for(int i=0;i<n;i+=2*b)for(int j=i;j<i+b;++j){
  int x=p[j],y=p[j+b];p[j]=x+y;p[j+b]=x-y;
 }
}
int w;
int pw(int x){return (__builtin_popcount(x)+1)/2;}
int B(int x){
 int m=w==464?pw(x)-1:w==520?pw(x&63)+pw((x>>6)&3)+pw(x>>8)-2:pw(x&15)+pw((x>>4)&15)-pw(x>>8);
 return ((m+9)&3)<2;
}
int H[256];
vector<array<int,16>> G,spaces;
int best=0,calls;
void init(){
 for(int k=15;k<256;k++)if(__builtin_popcount(k)==4){
  vector<int> a[4];int m=0;
  for(int bit=1;bit<256;bit*=2)if(k&bit){
   int low=(bit-1)&~k;
   for(int b=low;;b=(b-1)&low){a[m].push_back(bit+b);if(!b)break;}
   m++;
  }
  for(int p:a[0])for(int q:a[1])for(int r:a[2])for(int s:a[3]){
   array<int,16> t={0,p,q,p^q,r,p^r,q^r,p^q^r};
   for(int i=0;i<8;++i)t[8+i]=s^t[i];
   spaces.push_back(t);
  }
 }
 assert(spaces.size()==200787);
 for(int mask=0;mask<(1<<11);mask++){
  array<int,16> v;
  for(int a=0;a<16;++a){
   int y=0,j=0;
   for(int s=0;s<16;s++)if(__builtin_popcount(s)<=2)y^=((a&s)==s)&(mask>>j++&1);
   v[a]=y;
  }
  fw(v.data(),16);
  if(v[0]!=6)continue;
  for(int i=1;i<16;++i)assert(abs(v[i])==2);
  G.push_back(v);
 }
 assert(G.size()==448);
}
void test(int r,int s,int level){
 int b=__builtin_ctz(r);if(s>>b&1)s^=r,level^=(level&1)<<1;
 int c=__builtin_ctz(s);
 if(r>>c&1)r^=s,level^=(level>>1);
 int n=0;
 for(int a=0;a<1024;a++)if((__builtin_parity(a&r)+2*__builtin_parity(a&s))==level)H[n++]=B(a);
 assert(n==256);fw(H,256);
 if(H[0]<=best)return;
 calls++;
 for(auto &t:spaces){
  int v[16],k=6*H[0];v[0]=H[0];
  for(int i=1;i<16;++i)k+=2*abs(v[i]=H[t[i]]);
  if(k<=16*best)continue;
  for(auto &h:G){
   int dot=0;for(int i=0;i<16;++i)dot+=h[i]*v[i];
   assert(dot%16==0);
   best=max(best,dot/16);
  }
 }
}

vector<array<int,4>> rows;
void addRows(vector<int> v,int pos,int a,int b,int c){
 if(!v.empty()){
  int n=v.back();v.pop_back();
  for(int i=0;i<=n;i++)for(int j=0;i+j<=n;j++)for(int k=0;i+j+k<=n;k++){
   int aa=((1<<i)-1)<<pos,bb=((1<<j)-1)<<(pos+i),cc=((1<<k)-1)<<(pos+i+j);
   addRows(v,pos+n,a+aa,b+bb,c+cc);
  }
  return;
 }
 if(!a||!(b+c)||!((__builtin_popcount(a)>=__builtin_popcount(b))&&(__builtin_popcount(b)>=__builtin_popcount(c))))return;
 int m[4]={};
 for(int u=0;u<1024;u++)m[__builtin_parity(u&(a+c))+2*__builtin_parity(u&(b+c))]+=B(u);
 for(int d=0;d<4;d++)rows.push_back({m[d],a+c,b+c,d});
}
int main(){
 init();
 for(int W:{464,520,528}){
  w=W;
  rows.clear();best=0;calls=0;
  addRows(w==464?vector<int>{10}:w==520?vector<int>{2,2,6}:vector<int>{2,4,4},0,0,0,0);
  sort(rows.rbegin(),rows.rend());
  assert(!rows.empty());
  for(auto [m,r,s,d]:rows)if(m>best)test(r,s,d);
  assert(best==(w==464?60:w==520?74:76));
  cout<<w<<" xor max "<<best<<" tested "<<calls<<" ambient sections of "<<rows.size()<<endl;
 }
}
