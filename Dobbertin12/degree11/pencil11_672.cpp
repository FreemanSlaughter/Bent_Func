// Phase cover on eleven essential dimensions. See pencil11_672.md.
#include <bits/stdc++.h>
namespace ten11 {
using namespace std;
namespace cut9 {
#include "phase576bounds.cpp"
}
using U=uint64_t;
int T[2048];long long countR,countP;
constexpr int N=2048;
int floor4,D0;
void set_weight(int w){
 assert(w>=672&&w<=952&&w%8==0);
 floor4=7*w/4+4;
 D0=2*((floor4+7)/8);
}
alignas(64) short H[55][2048];
int first(U v){return __builtin_ctzll(v);}
// Every projection record can have many lifts with identical nine-flat data.
struct Profile {
 int t[4], cost[65];
};
unordered_map<U,Profile> table;
int base[4][9];
template<class Truth> void init(const Truth& q){
 for(int x=0;x<2048;x++){
   T[x]=q[x];assert((T[x]&1)==T[x]);
   int j=0;for(int a=0;a<11;a++)for(int b=0;b<a;b++)H[j++][x]=(x>>a)&(x>>b)&1;
 }
 for(int z=0;z<4;z++)for(int a=0;a<9;a++)for(int b=0;b<a;b++){
  int x=4<<a,y=4<<b;
  if(T[z]^T[z^x]^T[z^y]^T[z^x^y])base[z][a]|=1<<b,base[z][b]|=1<<a;
 }
 for(int x=0;x<N;x+=4)assert(!T[x]);
}
const Profile& profile(U key){
 auto [it,added]=table.try_emplace(key);
 auto &w=it->second;
 if(!added)return w;
 int p[9]={};
 for(int a=0;a<9;a++)for(int b=0;b<a;b++){
  int j=(a+2)*(a+1)/2+b+2;
  if(key>>j&1)p[a]|=1<<b,p[b]|=1<<a;
 }
 cut9::Data D;
 for(int t=0;t<4;t++){
  int q[9];for(int j=0;j<9;j++)q[j]=base[t][j]^p[j];
  w.t[t]=D.a[t]=cut9::hr(q);
  D.G[t]=cut9::gamma1(q);
 }
 cut9::book.build(D,w.cost);
 return w;
}
long long passed;
constexpr U pure(){
 U z=0;
 for(int i=0;i<11;i++)for(int j=2;j<i;j++)z|=1ULL<<(i*(i-1)/2+j);
 return z;
}
// Walsh transform on all eleven bits.
template<int w> inline void fwht(short* r){
 for(int i=0;i<2048;i+=2*w)for(int j=i;j<i+w;j++){
  int a=r[j],b=r[j+w];r[j]=a+b;r[j+w]=a-b;
 }
 if constexpr(w<1024)fwht<w*2>(r);
}
void test(U g){
 ++countR;
 alignas(64) short r[2048];
 for(int i=0;i<2048;i++)r[i]=T[i];
 for(U m=g;m;m&=m-1){
  auto h=H[first(m)];
  for(int x=0;x<2048;x++)r[x]^=h[x];
 }
 for(int i=0;i<2048;i++)r[i]=1-2*r[i];
 fwht<1>(r);
 int cnt[129]={};
 for(int x=0;x<2048;x++){
  int mag=abs(r[x]);assert(mag%16==0);cnt[mag/16]++;
 }
 int s=0,left=1024+D0/2,t=128;
 while(left){
  int n=min(cnt[t],left);
  s+=t*n;left-=n;
  if(!left)break;
  --t;
 }
 if(s<8*(32+D0+36))return;
 countP++;
 const auto&w=profile(g&pure());

 int cum=0;
 for(int i=128;i>=t;i--)cum+=cnt[i];
 int j=0,A=999,B=0,C=0;
 for(int d=D0;d<700;d+=2){
  int e=s/2-128-4*d;
  if(e<144)break;
  while(cum<=1024+d/2){assert(t>0);cum+=cnt[--t];}
  s+=t;
  while(j<=62&&w.cost[j]>e)j++;
  if(j>62)break;
  int b=(4*d-floor4)/3;
  if(b<2*j)continue;
  A=min(A,2*j);B=max(B,b);C=max(C,e);
 }
 if(A>128)return;
 passed++;
 cout<<0<<' '<<g;

 cout<<":";
 for(int i=128;i>0;i--)if(cnt[i])cout<<' '<<i<<'.'<<cnt[i];
 cout<<": ";for(int x:w.t)cout<<x;
 cout<<' '<<A<<' '<<B<<' '<<C<<'\n';
}
}

using namespace std;
using L=uint64_t;
using Mat=array<int,9>;
bool drop;
int idx,lenT,terms[100];
Mat id;
int bitalt[512];
L parts[9][9];
L wedge(int a,int b){
 L r=0;
 for(;a;a&=a-1)for(int z=b;z;z&=z-1)r^=parts[__builtin_ctz(a)][__builtin_ctz(z)];
 return r;
}
int par(int x){return __builtin_parity(x);}
int bit(L mask){return __builtin_ctzll(mask);}
int act(Mat const& g,int a){
 int r=0; for(;a;a&=a-1)r^=g[bit(a)]; return r;
}
Mat mult(Mat const&g,Mat const&h){
 Mat r; for(int i=0;i<9;i++)r[i]=act(g,h[i]); return r;
}
Mat inv(Mat g){
 Mat h=id;
 for(int i=0;i<9;i++){
  int k=i;while(k<9&&!(g[k]>>i&1))k++;assert(k<9);
  swap(g[k],g[i]);swap(h[k],h[i]);
  for(int j=0;j<9;j++)if(j!=i&&(g[j]>>i&1))g[j]^=g[i],h[j]^=h[i];
 }
 assert(g==id);return h;
}
L pivot[36],out[36],pols[4];
int xs[36],ys[36],dims;
int T[4][512];
L reduce9(L a){
 for(int i=0;i<36;i++)if(pivot[i]&&(a>>i&1))a^=pivot[i];
 return a;
}
L packed(L a){
 L r=0;for(int j=0;j<dims;j++)if(a&out[j])r|=1ull<<j;
 return r;
}
L lift(L a){
 L r=0;for(;a;a&=a-1)r^=out[bit(a)];
 return r;
}
L image(Mat const&g,L a){
 L r=0;
 for(;a;a&=a-1){int i=bit(a);r^=wedge(g[xs[i]],g[ys[i]]);}
 return reduce9(r);
}
struct Lookup9{
 int tab[3][256]={};
 int apply(int x)const{return tab[0][x&255]^tab[1][(x>>8)&255]^tab[2][x>>16];}
};
mt19937 rng(932189);
vector<Mat> choose(const vector<Mat>&g,int n){
 if(g.size()<=n)return g;
 vector<Mat> r;
 for(int j=0;j<n;j++){
  Mat a=id;for(int k=0;k<24;k++)a=mult(g[rng()%g.size()],a);
  if(a!=id)r.push_back(a);
 }
 return r;
}
long long covered,visits,calls[4],iters[4],counts[4];
// Bilinear forms and bases for section period spaces.
Mat row[4];
vector<int> period[4];

L mask(int i,int j){return 1ull<<(j*(j-1)/2+i);}
int crosscnt[19];
void initialize(){
 for(int z=1;z<=3;z++){
  for(L r=pols[z];r;r&=r-1){
   int i=xs[bit(r)],j=ys[bit(r)];
   row[z][i]^=1<<j;row[z][j]^=1<<i;
  }
  array<int,9> basis{};
  for(int u=1;u<512;u++){
   if(act(row[z],u)||T[z][u]!=T[z][0])continue;
   int h=u;while(h){
    int k=bit(h);
    if(!basis[k]){period[z].push_back(u);basis[k]=h;break;}
    h^=basis[k];
   }
  }
 }
}
struct Kernel {
 int rk=0,r[9];
 void make(Mat const&p){
  int piv[9]={},w[9];
  for(int i=0;i<9;i++){
   int a=p[i],b=1<<i;
   while(a){
    int j=bit(a);
    if(!piv[j]){piv[j]=a;w[j]=b;break;}
    a^=piv[j];b^=w[j];
   }
   if(!a)r[rk++]=b;
  }
  assert(rk&1);
 }
};
// Equations on the frequency and cross terms for each intersection.
struct Intersections {
 int num[16]={},cc[16][36]={},m[16];
 int val[16][3]={};
 int rho[4];

 void make(Mat const& P){
  Kernel rad[4];int rows[4][9];
  for(int z=0;z<4;z++){
   Mat q;for(int i=0;i<9;i++)q[i]=row[z][i]^P[i];
   rad[z].make(q);
   rho[z]=(9-rad[z].rk)/2;
   for(int i=0;i<rad[z].rk;i++){
    int r=rad[z].r[i],a=0;
    for(int w=r;w;w&=w-1)a^=P[bit(w)]&(w&(w-1));
    a=par(a)^T[z][0]^T[z][r];
    rows[z][i]=r|((z&1?r:0)<<9)|((z&2?r:0)<<18)|(a<<27);
   }
  }
  for(int j=1;j<16;j++){
   int piv[9]={};int size=512;
   for(int y=j;y;y&=y-1){
    int z=bit(y);
    for(int l=0;l<rad[z].rk;l++){
     int w=rows[z][l];
     while(w&511){
      int b=bit(w);
      if(!piv[b]){piv[b]=w;size>>=1;break;}
      w^=piv[b];
     }
     if(w&&!(w&511))cc[j][num[j]++]=w>>9;
    }
   }
   m[j]=size;
   int b[4]={};for(int i=0;i<4;i++)if(j>>i&1)b[i]=1<<(4-rho[i]);
   for(int s:{1,-1}){
    int t[3]={};
    for(int h=0;h<4;h++){
     int x=abs(b[0]+(h&1?-1:1)*b[1]+(h&2?-1:1)*b[2]+(par(h)?-s:s)*b[3]);
     for(int k=0;k<3;k++)t[k]+=max(0,x-k);
    }
    for(int k=0;k<3;k++)val[j][k]=max(val[j][k],t[k]);
   }
  }
  for(int j=1;j<16;j*=2)for(int t=j;t<16;t++)if(t&j)
   for(int k=0;k<3;k++)val[t][k]-=val[t^j][k];
  for(int j=1;j<16;j++)for(int k=0;k<3;k++)val[j][k]*=m[j];
 }
 bool pass(int ab,const int *cost){
  int s[3]={};
  for(int j=1;j<16;j++){
   int t=0;
   for(int k=0;k<num[j];k++)t|=par(cc[j][k]&(ab|1<<18));
   if(!t)for(int k=0;k<3;k++)s[k]+=val[j][k];
  }
  for(int i=0;i<=62;i++){
   int d=2*((ten11::floor4+6*i+7)/8);
   int w=1024+d/2;
   int v=min(s[0],min(s[1]+w,s[2]+2*w));
   if(v>=128+4*d+max(144,cost[i]))return true;
  }
  return false;
 }
};
// Optimistic single-section costs, indexed by the four half-ranks and A/2.
const int* coarse(const int r[4]){
 static int C[625][63];static bool known[625];
 int u=0;for(int i=0;i<4;i++)u=u*5+r[i];
 if(!known[u]){
  known[u]=true;
  auto &book=ten11::cut9::book;
  for(int i=0;i<=62;i++){
   if(!book.ok(2*i)){C[u][i]=9999;continue;}
   for(int j=0;j<4;j++){
    int best=9999;
    for(int a=0;a<=128;a+=2)if(book.ok(a)&&book.possible(r[j],2*i,a))
      best=min(best,book.bill(r[j],a));
    C[u][i]+=best;
   }
  }
 }
 return C[u];
}
bool extraCheck=false;
long long checked=0;

// Remove translations and independent period shifts before computing costs.
void test(L p){
 visits++;
 int piv[18]={};
 auto put=[&](int h){while(h){int j=bit(h);if(!piv[j]){piv[j]=h;break;}h^=piv[j];}};
 for(int i=0;i<9;i++)put(row[1][i]|(row[2][i]<<9));
 L g=0;
 Mat P={};
 for(L r=p;r;r&=r-1){
  int i=xs[bit(r)],j=ys[bit(r)];
  P[i]^=1<<j;P[j]^=1<<i;g|=mask(i+2,j+2);
 }
 for(int z=1;z<=3;z++)for(int h:period[z]){
  int a=act(P,h);
  put(z==1?a<<9:z==2?a:a|(a<<9));
 }
 int code[18];L spare[18];int l=0;
 for(int i=0;i<18;i++)if(!piv[i])code[l]=1<<i,spare[l++]=mask(i/9,2+i%9);
 ++crosscnt[l];
 Intersections co; co.make(P);
 int a=0;
 const int *initial=coarse(co.rho), *exact=nullptr;
 checked+=(drop?1:2)*(1<<l);
 for(int i=0;i<(1<<l);i++){
  if(i)g^=spare[bit(i)],a^=code[bit(i)];
  if(!extraCheck){
   if(!co.pass(a,initial))continue;
   if(!exact){
    auto &data=ten11::profile(g&ten11::pure());
    for(int z=0;z<4;z++)assert(data.t[z]==co.rho[z]);
    exact=data.cost;
   }
   if(!co.pass(a,exact))continue;
  }
  ten11::test(g);
  if(!drop)ten11::test(g^1);
 }

}

vector<int> splits;
// Quotient projection, orbit traversal and stabilizers for each fiber.
void run(int pos,L base,long long size,vector<Mat>G){
 calls[pos]++;
 int lo=splits[pos],hi=splits[pos+1],n=hi-lo;assert(n<=24);
 bool end=hi==dims;
 int N=1<<n;
 vector<Lookup9> F(G.size());
 vector<Mat> R;
 for(int i=0;i<G.size();i++){
  auto &g=G[i];
  auto z=packed(image(g,base)^base);
  assert((z&((1ull<<lo)-1))==0);
  int d=(z>>lo)&(N-1);
  auto &m=F[i].tab;
  for(int j=0;j<n;j++){
   auto a=packed(image(g,out[lo+j]));assert((a&((1ull<<lo)-1))==0);
   m[j/8][1<<(j%8)]=(a>>lo)&(N-1);
  }
  for(auto &b:m)for(int j=1;j<256;j++)if(j&(j-1))b[j]=b[j&(j-1)]^b[j&-j];
  for(int &u:m[0])u^=d;
  if(!end)R.push_back(inv(g));
 }
 vector<int> seen(N,-1),q;
 vector<Mat> A,B;
 long long total=0;
 for(int x=0;x<N;x++)if(seen[x]<0){
  counts[pos]++;
  q.clear();q.push_back(x);seen[x]=0;
  if(!end){A.clear();B.clear();A.push_back(id);B.push_back(id);}
  for(int j=0;j<q.size();j++)for(int k=0;k<G.size();k++){
    int y=F[k].apply(q[j]);
    if(seen[y]<0){
     seen[y]=q.size();q.push_back(y);
     if(!end){A.push_back(mult(G[k],A[j]));B.push_back(mult(B[j],R[k]));}
    }
  }
  L rep=base^lift(L(x)<<lo);
  if(end){
   test(rep);covered+=size*q.size();
  }else{
   vector<Mat> st;
   if(!G.empty()){
    int M=int(q.size()*G.size());
    for(int l=0;l<min(M,36);l++){
     int t=M>36?rng()%M:l;
     int j=t/G.size(),k=t%G.size(),y=F[k].apply(q[j]);
     Mat s=mult(B[seen[y]],mult(G[k],A[j]));
     if(s!=id)st.push_back(s);
    }
   }
   run(pos+1,rep,size*q.size(),choose(st,6));
  }
  total+=q.size();
 }
 iters[pos]+=total;assert(total==N);
}
int main(int argc,char**argv){
 cin>>idx>>lenT;
 for(int j=0;j<lenT;j++){
  int m;cin>>m;terms[j]=m;
  for(int z=0;z<4;z++)for(int y=0;y<512;y++)T[z][y]^=((4*y+z)&m)==m;
 }
 // The final y translation removes zu in these models.
 int weight=0;
 drop=true;
 for(int z=0;z<4;z++)for(int y=0;y<512;y++){
   weight+=T[z][y];
   if((T[z][y]^T[z][y^256])!=(z==3))drop=false;
 }
 ten11::set_weight(weight);
 int n;cin>>n;vector<Mat> G(n);
 for(int i=0;i<9;i++)id[i]=1<<i;
 for(Mat&g:G)for(int &b:g)cin>>b;
 int m;cin>>m;int s=0;vector<int> cut;
 while(m--){
  int k;cin>>k;
  while(k--){
   int a;cin>>a;assert(a>0&&a<512&&__builtin_popcount(a)==2&&!bitalt[a]);
   bitalt[a]=1;int b=bit(a),c=bit(a&(a-1));
   xs[s]=b;ys[s]=c;parts[b][c]=parts[c][b]=1ull<<s;
   for(int z=0;z<4;z++)pols[z]|=L(T[z][a]^T[z][1<<b]^T[z][1<<c]^T[z][0])<<s;
   s++;
  }
  cut.push_back(s);
 }
 assert(s==36&&pols[0]==0&&(pols[1]^pols[2])==pols[3]);
 for(int z=1;z<=2;z++){
  L b=reduce9(pols[z]);assert(b);pivot[bit(b)]=b;
 }
 vector<int> cs;
 for(int j=0;j<36;j++){
  if(!pivot[j])out[dims++]=1ull<<j;
  if(find(cut.begin(),cut.end(),j+1)!=cut.end()&&dims<34)cs.push_back(dims);
 }
 assert(dims==34);
 for(auto&g:G){
  auto h=inv(g);assert(mult(g,h)==id);
  for(int z=1;z<=3;z++){
   bool ok=false;
   for(int t=0;t<512&&!ok;t++){
    ok=true;
    for(int x=0;x<512;x++){
     int y=t;
     for(int j=0;j<9;j++)y^=par(g[j]&x)<<j;
     if(T[z][x]!=T[z][y]){ok=false;break;}
    }
   }
   assert(ok&&image(g,pols[z])==0);
  }
  for(int c:cs)for(int j=c;j<34;j++)assert((packed(image(g,out[j]))&((1ull<<c)-1))==0);
 }
 splits={0};
 extraCheck=(argc==2&&string(argv[1])=="--full");
 assert(extraCheck||argc==1);
 for(int j:{18,27}){
  int b=*min_element(cs.begin(),cs.end(),[&](int x,int y){return abs(x-j)<abs(y-j);});
  if(b>splits.back())splits.push_back(b);
 }
 splits.push_back(34);
 initialize();
 int tt[2048];
 for(int i=0;i<2048;i++)tt[i]=T[i%4][i/4];
 ten11::init(tt);
 run(0,0,1,choose(G,10));
 assert(covered==1ull<<34);
 cerr<<idx<<" "<<visits<<" "<<checked<<" "<<ten11::countR<<" "<<ten11::passed<<"\n";
}
