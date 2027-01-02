// Eight-bit sections of the divided square with three normal forms of the cubic part.
// This repeats check_quartic8.cpp and adds the normal form missing there:
// a direction whose derivative has half-ranks (1,3), see form292.md.
// The user supplies classify(), totals(), and the constants
//   SECTION_LIGHT  (largest weight of the lightest section, 62 here),
// before including this file. Compile with g++ -std=c++17 -O3. Keep assertions enabled.
// With SECTION_FORMS 4 a fourth normal form, half-ranks (2,2), is added. It is needed
// when SECTION_LIGHT is 66 or 70, see form300.md.
// Coordinates y0,...,y5,a,b are the bits of masks in order of increasing significance.
#include <bits/stdc++.h>
using namespace std;
int wt(int x){return __builtin_popcount(x);}
int lo(int x){return x&-x;}
int sym(int x){return ((x&85)<<1)^((x&170)>>1);}
int par(int x){return __builtin_parity(x);}
int q(int x){return par(x&(x>>1)&85);}
int C(int x){return wt(x&(x>>1)&85)>>1&1;}
vector<int> mon(int d,int n){
 vector<int> out;for(int i=0;i<(1<<n);i++)if(wt(i)==d)out.push_back(i);return out;
}
vector<int> pairs=mon(2,6),triples=mon(3,6);
int tr(int x,int v){return x^(par(x&sym(v))?v:0);}
#ifndef SECTION_FORMS
#define SECTION_FORMS 3
#endif
// The polars A of the b-derivative on the half a=0, as masks of pair monomials:
// zero, the hyperbolic pair y0 y1, the isotropic pair y0 y2, and y0 y1 + y2 y4.
const int AMASK[4]={0,1,2,257};
int Aval(int split,int y){
 int m=0;
 for(int u=AMASK[split];u;u^=lo(u)){int t=pairs[__builtin_ctz(u)];m^=((y&t)==t);}
 return m;
}
// Affine maps of the six y bits that fix q exactly and fix the polar of A.
using Map=array<int,64>;
bool admissible(int split,const Map& g){
 bool used[64]={};
 for(int x=0;x<64;x++){
  if(used[g[x]])return false;
  used[g[x]]=true;
  if(q(g[x])!=q(x))return false;
 }
 // g is affine
 for(int x=0;x<64;x++)for(int i=0;i<6;i++)
  if((g[x^(1<<i)]^g[x])!=(g[1<<i]^g[0]))return false;
 // A(g(x))+A(x) has degree at most one
 for(int i=0;i<6;i++)for(int j=0;j<i;j++){
  int s=0;
  for(int z:{0,1<<i,1<<j,(1<<i)|(1<<j)})s^=Aval(split,g[z])^Aval(split,z);
  if(s)return false;
 }
 return true;
}
vector<Map> generators(int split){
 vector<Map> G;
 auto add=[&](const Map& g){assert(admissible(split,g));G.push_back(g);};
 for(int v=1;v<64;v++){
  if(split==1&&v>3&&(v&3))continue;      // inside the pair or inside its complement
  if(split==2&&(v&5))continue;           // y0(v)=y2(v)=0
  if(split==3&&v>3&&v!=8&&v!=32&&v!=40)continue; // first pair, or the plane y0=y1=y2=y4=0
  Map g;
  for(int x=0;x<64;x++)g[x]=tr(x,v)^(q(v)?0:v);
  add(g);
 }
 if(split==2){
  Map s,t;
  for(int x=0;x<64;x++){
   s[x]=((x&3)<<2)|((x>>2)&3)|(x&48);              // exchange the first two pairs
   t[x]=x^((x>>2&1))^((x>>1&1)<<3);                 // y0+=y2, y3+=y1
  }
  add(s);add(t);
 }
 if(split>=2){
  // Further elements of the stabilizer found as products of transvections.
  mt19937 rng(292);
  int found=0;
  for(int it=0;it<200000&&found<24;it++){
   Map g;iota(g.begin(),g.end(),0);
   int len=2+rng()%5;
   for(int k=0;k<len;k++){
    int v=1+rng()%63;
    for(int x=0;x<64;x++)g[x]=tr(g[x],v)^(q(v)?0:v);
   }
   if(admissible(split,g)){G.push_back(g);found++;}
  }
 }
 return G;
}
int K=1<<20;
int p[1<<20];
int root(int i){while(p[i]!=i)i=p[i]=p[p[i]];return i;}
// Orbit representatives of the cubic part D' under the maps above.
// A map g sends C3+D' to C3+D'' modulo quadratics, and D'' is affine in D'.
vector<int> reps(int split){
 iota(p,p+K,0);
 static int m[1<<20];
 for(const Map& g:generators(split)){
  int col[20]={};int offset=0;
  for(int j=0;j<20;j++){
   int s=triples[j];
   for(int i=s;i;i=(i-1)&s){
    offset^=(C(g[i])^C(g[0]))<<j;
    int lin=g[i]^g[0];
    for(int k=0;k<20;k++)if((lin&triples[k])==triples[k])col[k]^=1<<j;
   }
  }
  m[0]=offset;
  for(int i=0;i<K;i++){
   if(i)m[i]=m[i^lo(i)]^col[__builtin_ctz(i)];
   int a=root(i),b=root(m[i]); if(a!=b)p[a]=b;
  }
 }
 vector<int> out;
 for(int i=0;i<K;i++) if(root(i)==i)out.push_back(i);
 return out;
}
int q6;
int rank2(int u){
 int row[6]={};for(int i=0;i<15;i++)if(u>>i&1){
  int a=lo(pairs[i]),b=a^pairs[i];row[__builtin_ctz(a)]^=b;row[__builtin_ctz(b)]^=a;}
 int r=0;
 for(int i=0;i<6;i++){
   int k=r;while(k<6&&!(row[k]>>i&1))k++;if(k==6)continue;
   swap(row[k],row[r]);for(int j=r+1;j<6;j++)if(row[j]>>i&1)row[j]^=row[r];r++;
 }return r;
}
int wal[32768],scores[256][16384],cols[256][24],score[32768];
void classify(int sp,int d,int b);
void totals();
void init();
long candidates[4];
// Orbits of the 32768 alternating forms on six bits under the symplectic group of q.
int orbit[32768];
int oroot(int i){while(orbit[i]!=i)i=orbit[i]=orbit[orbit[i]];return i;}
void formOrbits(){
 iota(orbit,orbit+32768,0);
 for(int v=1;v<64;v++){
  int img[15];
  for(int i=0;i<15;i++){
   // The pair monomial i after the substitution y -> y + <y,v> v, as a polar mask.
   int a=lo(pairs[i]),b=pairs[i]^a;
   int la=0,lb=0;       // the two linear forms y_a and y_b composed with the transvection
   for(int j=0;j<6;j++){
    int e=tr(1<<j,v);
    if(e&a)la|=1<<j;
    if(e&b)lb|=1<<j;
   }
   int m=0;
   for(int k=0;k<15;k++){
    int c=lo(pairs[k]),d=pairs[k]^c;
    if((bool(la&c)&&bool(lb&d))^(bool(la&d)&&bool(lb&c)))m|=1<<k;
   }
   img[i]=m;
  }
  for(int u=0;u<32768;u++){
   int w=0;
   for(int t=u;t;t^=lo(t))w^=img[__builtin_ctz(t)];
   int x=oroot(u),y=oroot(w);
   if(x!=y)orbit[x]=y;
  }
 }
}
int main(){
 init();
 for(int i=0;i<15;i++)q6|=q(pairs[i])<<i;
 for(int i=0;i<32768;i++)wal[i]=32>>(rank2(i)/2);
 for(int i=0;i<32768;i++)score[i]=128-2*(wal[i]+wal[i^q6]);
 // Rank conditions used by the normal forms.
 assert(rank2(AMASK[1])==2&&rank2(AMASK[1]^q6)==4);
 assert(rank2(AMASK[2])==2&&rank2(AMASK[2]^q6)==6);
 assert(rank2(AMASK[3])==4&&rank2(AMASK[3]^q6)==4);
 // A polar is covered when it is carried to a normal form, or to a normal form plus q,
 // by the symplectic group. Every polar that is not covered has a large derivative bound:
 // at least 96 with three forms and at least 104 with four.
 formOrbits();
 int least=INT_MAX;
 for(int u=0;u<32768;u++){
  int i=rank2(u)/2,k=rank2(u^q6)/2;
  if(i>k)swap(i,k);
  assert(i+k>=3);
  bool covered=false;
  for(int f=0;f<SECTION_FORMS;f++)
   covered|=oroot(u)==oroot(AMASK[f])||oroot(u)==oroot(AMASK[f]^q6);
  bool normal=(i==0&&k==3)||(i==1&&k==2)||(i==1&&k==3)||(SECTION_FORMS>3&&i==2&&k==2);
  assert(covered==normal);
  if(!normal)least=min(least,score[u]);
  else assert(score[u]==(i==0?56:k==2?(i==1?80:96):88));
 }
 assert(least==(SECTION_FORMS>3?104:96));
 assert(255*least>2*SECTION_LIGHT*(256-SECTION_LIGHT));
 for(int v=1;v<256;v++){
   int a=lo(sym(v));vector<int> b;
   for(int i=1;i<256;i*=2)if(i!=a&&sym(i)!=a)
    b.push_back(i^(par(i&sym(v))?a:0));
   assert(b.size()==6);
   int c[14]={};
   for(int i=0;i<15;i++){
    int t=pairs[i],x=b[__builtin_ctz(t)],y=b[__builtin_ctz(t^lo(t))];
    assert((q6>>i&1)==par(sym(x)&y));
    for(int z:{0,x,y,x^y,v,v^x,v^y,v^x^y}){
      cols[v][20]^=C(z)<<i; cols[v][21]^=((z&131)==131)<<i;
      cols[v][22]^=((z&133)==133)<<i;
      cols[v][23]^=((z&148)==148)<<i;
      for(int j=0;j<20;j++)cols[v][j]^=((z&triples[j])==triples[j])<<i;
      for(int j=0;j<14;j++)c[j]^=((z&(64|pairs[j]))==(64|pairs[j]))<<i;
    }
   }
   for(int i=1;i<16384;i++)scores[v][i]=scores[v][i^lo(i)]^c[__builtin_ctz(i)];
 }
 for(int split=0;split<SECTION_FORMS;split++){
  auto D=reps(split); cerr<<"A "<<split<<" orbits "<<D.size()<<endl;
  long count=0;
  if(split<2)assert(D.size()==(split?484u:18u));
  for(int d:D){
   static int S[16384];
   fill(S,S+16384,0);
   for(int v=1;v<256;v++){
    int a=cols[v][20];
    if(split==1)a^=cols[v][21];
    if(split==2)a^=cols[v][22];
    if(split==3)a^=cols[v][21]^cols[v][23];
    for(int t=d;t;t^=lo(t))a^=cols[v][__builtin_ctz(t)];
    for(int i=0;i<16384;i++)S[i]+=score[a^scores[v][i]];
   }
   for(int i=0;i<16384;i++){
    if(S[i]<=2*SECTION_LIGHT*(256-SECTION_LIGHT)){classify(split,d,i);count++;}
   }
  }
  candidates[split]=count;
  cout<<"Split "<<split<<", candidates "<<count<<"\n";
  if(SECTION_LIGHT==62&&split<2)assert(count==(split?11584:12535));
 }
 totals();
 return 0;
}
using A=array<short,64>;
template<int d> inline __attribute__((always_inline)) void fw(A &a){
 for(int i=0;i<64;i+=2*d)for(int j=i;j<i+d;j++){int x=a[j],y=a[j+d];a[j]=x+y;a[j+d]=x-y;}
 if constexpr(d<32)fw<d*2>(a);
}
A T[32768],H[32768];int mx[32768];
struct Hit{int w,u,a,b,c,k;
 int polar()const{return u|((a^b)<<15)|((a^c)<<21)|(par(k)<<27);}
};
void init(){
 for(int i=0;i<32768;i++)for(int x=0;x<64;x++){
  if(i==0)T[i][x]=1;else{int p=pairs[__builtin_ctz(i)];T[i][x]=T[i^lo(i)][x]*((x&p)==p?-1:1);}
 }
}
void prep(int d){
 for(int x=0;x<64;x++){
   int y=C(x);
   for(int t=d;t;t^=lo(t)){int m=triples[__builtin_ctz(t)];y^=((x&m)==m);}
   for(int u=0;u<32768;u++)H[u][x]=(y?-1:1)*T[u][x];
 }
 for(int u=0;u<32768;u++){
  fw<1>(H[u]);short r=0;for(short z:H[u])r=max(r,short(abs(z)));mx[u]=r;
 }
}
// All quadratic corrections of weight at most cut. Here sp is the mask of A,
// and the four sections ab=00,10,01,11 have pure quadratic parts u, u+b, u+sp, u+b+sp+q6.
// scanEach visits them one at a time and stores nothing.
template<class Visit> void scanEach(int sp,int b,int cut,Visit visit){
 int best=256-2*cut;
 for(int u=0;u<32768;u++){
   int v=u^b,w=u^sp,r=v^sp^q6;
   if(mx[u]+mx[v]+mx[w]+mx[r]<best)continue;
   for(int a=0;a<64;a++)if(abs(H[u][a])+mx[v]+mx[w]+mx[r]>=best)
    for(int c=0;c<64;c++)if(abs(H[u][a])+abs(H[v][c])+mx[w]+mx[r]>=best)
     for(int e=0;e<64;e++){
       int t[4]={H[u][a],H[v][c],H[w][e],H[r][a^c^e]};
       if(abs(t[0])+abs(t[1])+abs(t[2])+abs(t[3])<best)continue;
       for(int k=0;k<16;k++){
        int z=0;for(int i=0;i<4;i++)z+=k>>i&1?-t[i]:t[i];
        if(z>=best)visit(Hit{(256-z)/2,u,a,c,e,k});
       }
     }
 }
}
vector<Hit> scan(int sp,int b,int cut){
 vector<Hit> hits;
 scanEach(sp,b,cut,[&](const Hit& h){hits.push_back(h);});
 sort(hits.begin(),hits.end(),[](Hit a,Hit b){return a.w<b.w;});return hits;
}
