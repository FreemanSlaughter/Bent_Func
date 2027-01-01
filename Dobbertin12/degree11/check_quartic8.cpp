// Exact classification of small-weight corrections to the divided square in eight bits.
// Compile with g++ -std=c++17 -O3 -march=native. Keep assertions enabled.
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
int K=1<<20;
int p[1<<20];
int root(int i){while(p[i]!=i)i=p[i]=p[p[i]];return i;}
int tr(int x,int v){return x^(par(x&sym(v))?v:0);}
vector<int> reps(bool split){
 iota(p,p+K,0);
 static int m[1<<20];
 for(int v=1;v<64;v++){
  if(split&&v>3&&(v&3))continue;
  int col[20]={};int offset=0;
  for(int j=0;j<20;j++){
   int s=triples[j];
   for(int i=s;i;i=(i-1)&s){
    int t=tr(i,v)^(q(v)?0:v);
    offset^=(C(t)^C(q(v)?0:v))<<j;
    for(int k=0;k<20;k++)if((tr(i,v)&triples[k])==triples[k])col[k]^=1<<j;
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
int wal[32768],scores[256][16384],cols[256][22],score[32768],half[256][64];
void classify(int sp,int d,int b);
void totals();
void init();
int main(){
 init();
 for(int i=0;i<15;i++)q6|=q(pairs[i])<<i;
 for(int i=0;i<32768;i++)wal[i]=32>>(rank2(i)/2);
 for(int i=0;i<32768;i++)score[i]=128-2*(wal[i]+wal[i^q6]);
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
      for(int j=0;j<20;j++)cols[v][j]^=((z&triples[j])==triples[j])<<i;
      for(int j=0;j<14;j++)c[j]^=((z&(64|pairs[j]))==(64|pairs[j]))<<i;
    }
   }
   for(int i=1;i<16384;i++)scores[v][i]=scores[v][i^lo(i)]^c[__builtin_ctz(i)];
 }
 for(int split=0;split<=1;split++){
  auto D=reps(split); cerr<<"A "<<split<<" orbits "<<D.size()<<endl;
  int count=0;
  assert(D.size()==(split?484:18));
  for(int d:D){
   int S[16384]={};
   for(int v=1;v<256;v++){
    int a=cols[v][20]^(split?cols[v][21]:0);
    for(int t=d;t;t^=lo(t))a^=cols[v][__builtin_ctz(t)];

    for(int i=0;i<16384;i++)S[i]+=score[a^scores[v][i]];
   }
   for(int i=0;i<16384;i++){
    if(S[i]<=2*62*194){classify(split,d,i);count++;}
   }
  }
  cout<<"Split "<<split<<", candidates "<<count<<"\n";
  assert(count==(split?11584:12535));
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
int rank8(int code){
 int row[8]={};
 for(int i=0;i<28;i++)if(code>>i&1){
  int m=i<15?pairs[i]:i<21?64|(1<<(i-15)):i<27?128|(1<<(i-21)):192;
  int a=lo(m),b=a^m;row[__builtin_ctz(a)]^=b;row[__builtin_ctz(b)]^=a;
 }
 int r=0;
 for(int i=0;i<8;i++){
  int k=r;while(k<8&&!(row[k]>>i&1))k++;if(k==8)continue;
  swap(row[k],row[r]);for(int j=r+1;j<8;j++)if(row[j]>>i&1)row[j]^=row[r];r++;
 }
 return r;
}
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
vector<Hit> scan(int sp,int b,int cut){
 vector<Hit> hits;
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
        if(z>=best)hits.push_back({(256-z)/2,u,a,c,e,k});
       }
     }
 }
 sort(hits.begin(),hits.end(),[](Hit a,Hit b){return a.w<b.w;});return hits;
}
#ifndef TEN_SECTIONS
map<vector<int>,int> stats;
void classify(int sp,int d,int b){
 static int last=-1;
 if(last!=d){prep(d);last=d;}
 auto hits=scan(sp,b,62);
 int full=q6|(1<<27);
 vector<int> w;
 for(auto h:hits)w.push_back(h.w);
 stats[w]++;
 if(w.empty())return;
 if(w.front()==46){
    hits=scan(sp,b,74);
    assert(hits.size()==1123);
    for(auto h:hits)if(h.w>46){
     assert(h.w>=66);
     int r=rank8(hits[0].polar()^h.polar());
     if(h.w==66)assert(r==2);
     if(h.w==70)assert(r==4);
     if(h.w==74)assert(r<=6);
    }
 }
 for(size_t i=0;i<hits.size();i++)for(size_t j=0;j<i;j++){
   Hit x=hits[i],y=hits[j];
   int diff=x.polar()^y.polar();
   // The two ranks distinguish the rank-two cases at weight 1024.
   if(x.w+y.w<120 && rank8(diff)==2){
     assert(x.w+y.w==112);
     assert(rank8(diff^full)==6);
   }
   if(w.front()==46){
     if(diff==full && x.w+y.w<=140){
       int a=rank8(x.polar()^hits[0].polar());
       int c=rank8(y.polar()^hits[0].polar());
       assert((a==4&&c==4)||(a==6&&c==2));
     }
     continue;
   }
   int r=rank8(diff);
   if(w.front()==54){
     int target=y.w==54?(x.w==58?2:4):(x.w==58?4:6);
     assert(r==target);
   }else if(w.size()==4&&w.back()==58)assert(r==4);
   else assert(r==2);
 }
}
void totals(){
 using Tab=map<vector<int>,int>;
 const Tab expected={
   {{46},6},{{54,58,58,62},236},{{58,62},1020},
   {{58,62,62,62},788},{{58,58,58,58},44},{{62},14495},
   {{62,62},840},{{62,62,62},4462}};
 stats.erase(vector<int>{});
 for(auto [v,n]:stats){for(int x:v)cout<<x<<" ";cout<<" : "<<n<<"\n";}
 assert(stats==expected);
}
#endif
