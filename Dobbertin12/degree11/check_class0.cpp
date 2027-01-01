// Finite checks for class0.md. GNU C++17 with assertions.
#include<bits/stdc++.h>
using namespace std;
using F=unsigned __int128;
using L=unsigned long long;
int order[256],num[9];
F mon(int m){assert(__builtin_popcount(m)==4); return F(1)<<order[m];}
F hyper(int a,int b,int c,int d){
 F val=0;
 for(int x=a;x;x&=x-1)for(int y=b;y;y&=y-1)for(int z=c;z;z&=z-1)for(int t=d;t;t&=t-1){
   int w=(x&-x)|(y&-y)|(z&-z)|(t&-t);
   if(__builtin_popcount(w)==4)val^=mon(w);
 }
 return val;
}
F G[5];
// Multiplication matrices for eight covectors, in seven-column blocks.
L mult[36][10][128],lut[36][70];
int idx[256];
int bw(F f){return f>>64?128-__builtin_clzll(f>>64):f?64-__builtin_clzll(f):0;}
void init(){
 int n=0;
 for(int j=0;j<256;j++)order[j]=num[__builtin_popcount(j)]++;
 for(int r:{1,2})
 for(int a=1;a<256;a++)if(__builtin_popcount(a)==r){
   idx[a]=n;
   for(int b=1;b<256;b++)if(__builtin_popcount(b)==4&&!(a&b))lut[n][order[b]]=1ULL<<order[a|b];
   for(int j=0;j<10;j++)for(int i=1;i<128;i++)mult[n][j][i]=mult[n][j][i^(i&-i)]^lut[n][j*7+__builtin_ctz(i)];
   n++;
 }
 for(int j=0;j<4;j++){
  int m[5]={17,36,10,(j&1)?3:0,(j&2)?12:0};F f=0;
  for(int i:m)for(int k:m)if(i&&k&&i<k&&!(i&k))f^=mon(i|k);
  G[j+1]=f;
 }
}
struct val{int lo,betax,betay,r1,r2;};
val lower(F f){
 L A[36]={};
 for(int j=0;j<10;j++){
  int w=(f>>(7*j))&127;
  if(w)for(int i=0;i<36;i++)A[i]^=mult[i][j][w];
 }
 auto gr=[&](int a,int b){
  L p[56]={};int r=0;for(int i=a;i<b;i++){
   L x=A[i];while(x){
    int j=__builtin_ctzll(x);if(!p[j]){p[j]=x;r++;break;}x^=p[j];
   }
  }return r;
 };
 int r1=gr(0,8),r2=gr(8,36);
 auto beta=[&](int i){return !A[i]&&!A[i+1]?0:!A[i]||!A[i+1]||A[i]==A[i+1]?16:24;};
 int lo=max(32,2*(2+2*r1+r2));
 if(lo>32&&lo<48)lo=48;
 if(lo>48&&lo<56)lo=56;
 if(lo>56&&lo<60)lo=60;
 if(lo>60&&lo<64)lo=64;
 return {lo,beta(0),beta(2),r1,r2};
}
struct space{int d;int v[6];L mask;};
vector<space> sub[7];
void subsp(space x){
 sub[x.d].push_back(x);
 if(x.d==6)return;
 for(int i=x.d?x.v[x.d-1]+1:1;i<64;i++){
  L b=x.mask;space y=x;bool ok=true;
  while(b){
   int j=__builtin_ctzll(b)^i;b&=b-1;
   if(j<i){ok=false;break;}y.mask|=1ULL<<j;
  }
  if(ok){y.v[y.d++]=i;subsp(y);}
 }
}
L span2(L A,L B){
 while(B){int j=__builtin_ctzll(B);B&=B-1;
   L X=A;while(X){A|=1ULL<<(__builtin_ctzll(X)^j);X&=X-1;}
 }
 return A;
}
vector<int>comps(L m){
 vector<int>v;
 while(m!=~0ULL){
  int k=__builtin_ctzll(~m);v.push_back(k);L b=m;
  while(b){m|=1ULL<<(__builtin_ctzll(b)^k);b&=b-1;}
 }
 return v;
}
using V=array<int,4>; V third{};
long long final3;
long long total3,kept3,reach3[35];
int pro(int a,int k,int b){
 int x=a&63;for(int i=0;i<3;i++)if((a>>(6+i))&1)x^=(i==k)?b:(64<<(i>k));
 return x;
}
F pv(const V &u,int k,int b){
 return hyper(pro(u[0],k,b),pro(u[1],k,b),pro(u[2],k,b),pro(u[3],k,b));
}
int vals[3]={63,37,18};
int b9[512],v9[126];F g9[5];
F mon9(int t){return F(1)<<b9[t];}
F make9(V u){
 F h=0;
 for(int x=u[0];x;x&=x-1)for(int y=u[1];y;y&=y-1)for(int z=u[2];z;z&=z-1)for(int t=u[3];t;t&=t-1){
 int k=(x&-x)|(y&-y)|(z&-z)|(t&-t);if(__builtin_popcount(k)==4)h^=mon9(k);
 }return h;
}
int rk9(F f,int r){
 F piv[126]={};int cnt=0;
 for(int i=1;i<512;i++)if(__builtin_popcount(i)==r){
  F x=0; for(F b=f;b;b&=b-1){
   int j=v9[bw(b&-b)-1];if(!(i&j))x^=mon9(i|j);
  }
  while(x){int p=bw(x)-1;if(!piv[p]){piv[p]=x;cnt++;break;}x^=piv[p];}
 }
 return cnt;
}
void init9(){
 int t[10]={};for(int i=0;i<512;i++){
  b9[i]=t[__builtin_popcount(i)]++;if(__builtin_popcount(i)==4)v9[b9[i]]=i;
 }
 for(int j=0;j<4;j++){
 int m[5]={17,36,10,(j&1)?3:0,(j&2)?12:0};F f=0;
 for(int i:m)for(int k:m)if(i&&k&&i<k&&!(i&k))f^=mon9(i|k);
 g9[j+1]=f;
 }
}

// For three outside covectors first use selected eight-space restrictions.
// Then check multiplication ranks on all nine covectors and on the six
// inactive hyperplanes in the two neighboring sections.
void check3(V u,V v,int wt){
 total3++;
 int upper[5]={1,1,1,1,1};int flo[5][7]={};
 for(int j=0;j<5;j++)flo[j][j]=wt;
 for(int i=0;i<8;i++){
  reach3[i]++;
  int k=2-i%3,b=vals[i/3];
  F f=pv(u,k,b)^pv(v,k,b)^pv(third,k,b);
  int any=0;
  for(int s=0;s<5;s++)if(upper[s]){
   int *l=flo[s],sum=0;
   for(int j=0;j<5;j++){
    F a=f^G[s]^G[j];
    if(a){
     auto r=lower(a); l[j]=max(l[j],r.lo);if(!j){l[5]=max(l[5],r.betax);l[6]=max(l[6],r.betay);}
    }
    else l[j]=max(l[j],32);
    sum+=l[j];
    if(sum+32*(4-j)+l[5]+l[6]>340){upper[s]=0;break;}
   }
   any|=upper[s];
  }
  if(!any)return;
 }
 for(int s=0;s<5;s++)if(upper[s]){
  final3++;int *l=flo[s];
  F m9=make9(u)^make9(v)^make9(third);
  for(int j=0;j<5;j++){
   F t=m9^g9[s]^g9[j];l[j]=max(l[j],2*(1+rk9(t,1)+rk9(t,2)));
  }
  for(int g=0;g<2;g++){
   int b=0;for(int mask:{1,2,3}){
    int n=mask<<(2*g);int low=n&-n;
    auto red=[&](V x){
     for(int &p:x){if(p&low)p^=n;p=(p&(low-1))|((p>>1)&(-low));}return make9(x);};
    F z=red(u)^red(v)^red(third);
    for(F t=g9[s];t;t&=t-1){
      int i=v9[bw(t&-t)-1];V X{};int k=0;for(int a=i;a;a&=a-1)X[k++]=a&-a;z^=red(X);
    }
    if(!z)continue;
    int c=2+2*rk9(z,1)+rk9(z,2);
    // rank restricted in 8 variables
    c-=2+rk9(z,1)-1; // one dummy variable was included by rk9
    b+=max(c,16);
   }
   l[5+g]=max(l[5+g],(b+1)/2);
  }
  if(accumulate(l,l+7,0)>340)continue;
  kept3++;
 }
}
// If exactly two outside covectors occur, there is one nonzero
// radical direction annihilating the common fourth part.
using Floor=array<int,7>;
vector<Floor> ranks2;
void ranklists(){
 const int c[4]={0,64,96,112},d[4]={0,32,64,80};
 for(int k=0;k<16384;k++){
  int h[7]={};for(int j=0;j<7;j++)h[j]=(k>>(2*j))&3;
  Floor v;
  for(int j=0;j<7;j++)v[j]=(j<5?c:d)[h[j]];
  if(accumulate(v.begin(),v.end(),0)>340)continue;
  for(int t=1;t<8;t++){
   auto good=[&](int a,int b,int i,int j,int mask){
    return !__builtin_parity(t&mask)||h[a]+h[b]+h[i]+h[j]>=3;
   };
   if(good(1,2,0,5,1)&&good(3,4,0,5,5)&&
      good(1,3,0,6,2)&&good(2,4,0,6,6)&&
      good(1,4,5,6,7)&&good(2,3,5,6,3)&&
      good(1,2,3,4,4)) {ranks2.push_back(v);break;}
  }
 }
}
long long total2,stage2;
void check2(V u,V v,int wt){
 total2++;
 F f=hyper(u[0],u[1],u[2],u[3])^hyper(v[0],v[1],v[2],v[3])^hyper(third[0],third[1],third[2],third[3]);
 auto low=lower(f);
 if(low.lo>wt)return;
 for(int s=0;s<5;s++){
  Floor costs={};int sum=0;
  for(int j=0;j<5;j++){
   val g=s==j?low:lower(f^G[s]^G[j]);
   costs[j]=s==j?wt:g.lo;
   if(!j){costs[5]=g.betax;costs[6]=g.betay;sum=costs[5]+costs[6];}
   sum+=costs[j];
   if(sum+32*(4-j)>340)break;
  }
  if(!costs[4]||sum>340)continue;
  stage2++;
  for(auto &floor:ranks2){
   int bound=0;
   for(int j=0;j<7;j++)bound+=max(floor[j],costs[j]);
   assert(bound>340);
  }
 }
}
// Fix the six original covectors pointwise. The two four-spaces
// intersect them in u,v and have n common dimensions on projection.
void generate(int rho){
 auto test=(rho==2)?check2:check3;
 for(auto u:sub[4-rho]){
  V a{};for(int j=0;j<4;j++)a[j]=j<4-rho?u.v[j]:64<<(j-4+rho);
  test(a,V{},32);
 }
 for(int k=4-rho;k<=4;k++)for(int l=4-rho;l<=k&&l+k<=8-rho;l++){
  int n=8-rho-k-l;
  for(auto u:sub[k])for(auto v:sub[l]){
   if(k==l&&u.mask>v.mask)continue;
   vector<int>cos={0};
   for(int b:comps(span2(u.mask,v.mask))){
    int s=cos.size();for(int i=0;i<s;i++)cos.push_back(cos[i]^b);
   }
   V U{},V0{};
   for(int j=0;j<4;j++){
    U[j]=(j<k)?u.v[j]:(64<<(j-k));
    V0[j]=(j<l)?v.v[j]:(64<<((j-l)<n?j-l:4-k+j-l-n));
   }
   int r=__builtin_ctzll(__builtin_popcountll(u.mask&v.mask));
   // Choose j independent lifts modulo u+v in increasing greedy order.
   auto gen=[&](auto&& self,int j,V Y,L m,int first)->void{
    int t=r+n-j;
    if(t<=2)test(U,Y,(t==0)?60:t==1?56:48);
    if(j==n)return;
    for(int a:cos){
     if(a<=first)continue;
     L b=m,M=m;bool ok=true;
     while(b){
      int x=__builtin_ctzll(b)^a;b&=b-1;
      if(x<a){ok=false;break;}
      M|=1ULL<<x;
     }
     if(!ok)continue;
     Y[l+j]=V0[l+j]^a;
     self(self,j+1,Y,M,a);
    }
   };
   gen(gen,0,V0,1,0);
  }
 }
}
// Extra weight-56 possibility, two factors times a rank-six quadratic.
using B=vector<int>;
B spanlist(B b){
 B s={0};for(int x:b){int n=s.size();for(int i=0;i<n;i++)s.push_back(s[i]^x);}
 return s;
}
B complete(B u,B basis){
 B w;for(int x:basis){
  auto a=spanlist(u);
  if(find(a.begin(),a.end(),x)==a.end()){w.push_back(x);u.push_back(x);}
 }
 return w;
}
vector<B> symplectic(B basis){
 if(basis.empty())return {B{}};
 vector<B> out;
 int a=basis[0];basis.erase(basis.begin());
 for(int x:spanlist(basis))if(x){
  B v=complete({x},basis);
  for(B w:symplectic(v))for(int t:spanlist(v)){
   B k={a^t,x};k.insert(k.end(),w.begin(),w.end());out.push_back(k);
  }
 }
 return out;
}
int combo(int m,B q){int x=0;for(int i=0;i<(int)q.size();i++)if((m>>i)&1)x^=q[i];return x;}
void triples(int rho){
 for(space h:sub[8-rho]) {
  B fixed(h.v,h.v+h.d);
  for(int k=0;k<=min(2,rho);k++)for(space l:sub[2-k]){
   if(l.mask&~h.mask)continue;
   B p(l.v,l.v+l.d),u=complete(p,fixed),e;
   for(int j=0;j<rho;j++){
    if(j<k)p.push_back(64<<j);
    else e.push_back(64<<j);
   }
   int r=e.size();
   for(int t=0;t<=r/2;t++){
    int d=r-2*t;
    // Row space of linear forms paired with the remaining extra coordinates.
    for(space m:sub[d]){
     if(d&&m.v[d-1]>=(1<<(int)u.size()))continue;
     B w,base;
     for(int i=0;i<2*t;i++)base.push_back(e[i]);
     for(int i=0;i<d;i++){
      int x=combo(m.v[i],u);
      w.push_back(x);base.push_back(e[2*t+i]);base.push_back(x);
     }
     for(B y:symplectic(complete(w,u))){
      B a=base;a.insert(a.end(),y.begin(),y.end());
      assert(a.size()==6);
      V v={p[0],p[1],a[0],a[1]},q={p[0],p[1],a[2],a[3]};
      third={p[0],p[1],a[4],a[5]};
      if(rho==2)check2(v,q,56);else check3(v,q,56);
     }
    }
   }
  }
 }
 third=V{};
}

int main(){
 init();init9();space z{};z.mask=1;subsp(z);ranklists();
 generate(2);triples(2);
 cout<<"Two outside coordinates, records "<<total2<<", entering rank comparison "<<stage2<<", remaining 0"<<endl;
 generate(3);triples(3);
 cout<<"Three outside coordinates, records "<<total3<<", entering full Gram test "<<final3<<", remaining "<<kept3<<endl;
 assert(!kept3);
 assert(total2==5262622 && stage2==33513);
 assert(total3==3398934 && final3==1301);
}
