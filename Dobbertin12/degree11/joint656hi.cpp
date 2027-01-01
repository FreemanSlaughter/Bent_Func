// Joint comparison of the eight parallel sections through their common fourth part K.
// See joint656hi.md.  The rank and cost routines are those of high640pairs.cpp.
//
// A fourth form on eight coordinates is stored as 70 bits, the coefficient of the monomial
// on a four-set S at the index of the complement of S, as in the pair helper.
//
//   g++ -O3 -std=c++17 -fPIC -shared joint656hi.cpp -o joint.so
#include<bits/stdc++.h>
using namespace std;
using U=unsigned long long;
using L=unsigned __int128;
static int list4[70],list2[28],num[256];
static L pp[28][28];
struct Tab{ U a[8]; unsigned b[28]; };
static Tab table[10][128];
static int wfl[9][29];            // least weight of an eight-bit word with a fourth part of these ranks
static int zc[5][9][29];          // least cost of such a word on a section of given half-rank
static vector<L> vols;            // all 200787 volumes of four-dimensional spaces of linear forms
static vector<int> hval; static const int HB=20;

static int cost(int h,int d){     // cost 3d+4z with the charges of nine624e.md
 if(h==4){
  if(d==0)return 40;
  if(d==16)return 68;
  if(d==24)return 84;
  if(d==28)return 92;
 }
 if(h==3&&!d)return 16;
 return 3*d;
}
static int half(int h){           // half-rank of a polar given by its 28 coefficients
 int r[8]={},b[8]={},a=0;
 for(int i=1;i<8;i++){
  r[i]=h&((1<<i)-1);h>>=i;
  for(int z=r[i];z;z&=z-1) r[__builtin_ctz(z)]|=1<<i;
 }
 for(int z:r)while(z){
   int k=__builtin_ctz(z);
   if(!b[k]){b[k]=z;a++;break;}
   z^=b[k];
 }
 assert(a%2==0);return a/2;
}
static L divsq(int h){
 L t=0;
 for(int i=h;i;i&=i-1)for(int j=i&(i-1);j;j&=j-1)t^=pp[__builtin_ctz(i)][__builtin_ctz(j)];
 return t;
}
template <class T,int n,int m> static inline int rk(T (&a)[n]){
 T b[m]={};int h=0;
 for(T t:a)while(t){
  int j=__builtin_ctzll(t);
  if(!b[j]){b[j]=t;h++;break;}
  t^=b[j];
 }
 return h;
}
static int rankscore(L t){        // 32 R1 + R2 for the exterior multiplication ranks
 if(!t)return 0;
 Tab r=table[0][int(t&127)]; t>>=7;
 for(int j=1;j<10;j++,t>>=7){
  auto &u=table[j][int(t&127)];
  for(int k=0;k<8;k++)r.a[k]^=u.a[k];
  for(int k=0;k<28;k++)r.b[k]^=u.b[k];
 }
 return 32*rk<U,8,56>(r.a)+rk<unsigned,28,28>(r.b);
}
static inline U mix(L v){
 U x=U(v)^(U(v>>64)*0x9E3779B97F4A7C15ULL);
 x^=x>>29;x*=0xBF58476D1CE4E5B9ULL;x^=x>>32;
 return x;
}
static inline int findvol(L v){   // index of a volume, or -1
 U h=mix(v)>>(64-HB);
 for(;;h=(h+1)&((1u<<HB)-1)){
  int i=hval[h];
  if(i<0)return -1;
  if(vols[i]==v)return i;
 }
}
static int det4(const int *row,int S){   // determinant of the minor on the columns in S
 int m[4],c=0;
 for(int i=0;i<4;i++){
  int v=0,k=0;
  for(int t=S;t;t&=t-1,k++)if(row[i]>>__builtin_ctz(t)&1)v|=1<<k;
  m[i]=v;
 }
 for(int col=0;col<4;col++){
  int piv=-1;
  for(int i=c;i<4;i++)if(m[i]>>col&1){piv=i;break;}
  if(piv<0)return 0;
  swap(m[c],m[piv]);
  for(int i=0;i<4;i++)if(i!=c&&(m[i]>>col&1))m[i]^=m[c];
  c++;
 }
 return 1;
}
extern "C" int setup(){
 int a=0,b=0,c=0;
 for(int j=0;j<256;j++){
  if(__builtin_popcount(j)==4)num[j]=a,list4[a++]=j;
  if(__builtin_popcount(j)==2)num[j]=b,list2[b++]=j;
  if(__builtin_popcount(j)==3)num[j]=c++;
 }
 for(int i=0;i<28;i++)for(int j=0;j<28;j++)if(!(list2[i]&list2[j]))pp[i][j]=L(1)<<num[255^list2[i]^list2[j]];
 memset(table,0,sizeof table);
 for(int i=0;i<10;i++)for(int x=1;x<128;x++){
  auto &g=table[i][x];
  for(int t=x;t;t&=t-1){
   int d=list4[i*7+__builtin_ctz(t)];
   for(int h=d;h;h&=h-1)g.a[__builtin_ctz(h)]^=U(1)<<num[d^(h&-h)];
   for(int j=0;j<28;j++)if((d&list2[j])==list2[j])g.b[j]^=1<<num[d^list2[j]];
  }
 }
 auto mn=[](int d){return d==16?6:d==24?10:d==28?14:d==30?12:d-2;};
 for(int i=0;i<=8;i++)for(int j=0;j<=28;j++){
  int lo=i?2+2*i+j:0;
  int w=0;while(w<lo|| (w&&w<32&&((w!=16&&w!=24&&w!=28&&w!=30)||mn(w)<j)))w+=2;
  wfl[i][j]=w;
  for(int h=0;h<=4;h++)zc[h][i][j]=min(cost(h,w),w<=30?cost(h,30):999);
 }
 // all four-dimensional row spaces in reduced echelon form
 vols.clear();
 for(int P=0;P<256;P++)if(__builtin_popcount(P)==4){
  int piv[4],k=0;for(int t=P;t;t&=t-1)piv[k++]=__builtin_ctz(t);
  vector<pair<int,int>> fr;                     // free entries (row, column)
  for(int i=0;i<4;i++)for(int col=piv[i]+1;col<8;col++)if(!(P>>col&1))fr.push_back({i,col});
  for(int x=0;x<(1<<fr.size());x++){
   int row[4];for(int i=0;i<4;i++)row[i]=1<<piv[i];
   for(size_t t=0;t<fr.size();t++)if(x>>t&1)row[fr[t].first]|=1<<fr[t].second;
   L v=0;
   for(int s=0;s<70;s++)if(det4(row,list4[s]))v|=L(1)<<num[255^list4[s]];
   vols.push_back(v);
  }
 }
 hval.assign(1<<HB,-1);
 for(size_t i=0;i<vols.size();i++){
  U h=mix(vols[i])>>(64-HB);
  while(hval[h]>=0){assert(vols[hval[h]]!=vols[i]);h=(h+1)&((1u<<HB)-1);}
  hval[h]=int(i);
 }
 for(L v:vols)assert(rankscore(v)==32*4+6);
 return int(vols.size());
}
// Signature of a candidate K: the floor for the inactive even weight, then the eight floors
// for the odd weights.  Returns false when the least cost exceeds cap.
static bool signature(L K,const L *g,const int *r,int cap,int *sig){
 int tot=0;
 for(int j=0;j<8;j++){
  int w=rankscore(K^g[j]),a=w>>5,b=w&31;
  tot+=zc[r[j]][a][b];
  if(tot>cap)return false;
  sig[1+j]=wfl[a][b];
 }
 int w=rankscore(K);
 sig[0]=wfl[w>>5][w&31];
 sig[9]=tot;
 return true;
}
// p: the eight polars of one cut.  Writes the distinct signatures of all K for which some
// section has fourth part zero, or two sections have fourth parts zero or a volume, and whose
// least cost is at most cap.  Each signature has ten entries, the last being the least cost.
// Returns their number, or -1 when more than maxout occur.
extern "C" int joint(const int *p,int cap,int *out,int maxout){
 L g[8];int r[8];
 for(int i=0;i<8;i++){g[i]=divsq(p[i]);r[i]=half(p[i]);}
 set<array<int,10>> seen;
 array<int,10> s;
 auto tryK=[&](L K){ if(signature(K,g,r,cap,s.data()))seen.insert(s); };
 for(int i=0;i<8;i++)tryK(g[i]);
 for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){
  L D=g[i]^g[j];
  if(!D){
   bool first=true;                              // use each repeated value once
   for(int k=0;k<i;k++)if(g[k]==g[i])first=false;
   for(int k=i+1;k<j;k++)if(g[k]==g[i])first=false;
   if(first)for(L v:vols)tryK(g[i]^v);
   continue;
  }
  int w=rankscore(D);
  if((w&31)>12)continue;                         // not a sum of two volumes, ranks are subadditive
  for(L v:vols)if(findvol(D^v)>=0)tryK(g[i]^v);
 }
 if(int(seen.size())>maxout)return -1;
 int n=0;
 for(auto &q:seen){for(int t=0;t<10;t++)out[10*n+t]=q[t];n++;}
 return n;
}
// Accessors for the controls.
extern "C" void getvol(int i,U *out){ out[0]=U(vols[i]);out[1]=U(vols[i]>>64); }
extern "C" void getdivsq(int p,U *out){ L v=divsq(p);out[0]=U(v);out[1]=U(v>>64); }
extern "C" int ranks(int p,int q){ return rankscore(divsq(p)^divsq(q)); }
