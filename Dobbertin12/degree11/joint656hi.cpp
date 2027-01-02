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
static vector<array<int,4>> volrows; // a basis of the four linear forms of each volume
static vector<int> hval; static const int HB=20;
static vector<array<int,2>> planes;  // all 10795 planes of linear forms, by a basis a, b
static unsigned char rank6[1<<15];   // rank of a two-form on six coordinates
static int costw[5][64];             // least cost at weights from w on, at a given half-rank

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
 for(int h=0;h<=4;h++)for(int w=0;w<64;w++)costw[h][w]=min(cost(h,w),w<=30?cost(h,30):999);
 for(int i=0;i<=8;i++)for(int j=0;j<=28;j++)for(int h=0;h<=4;h++)assert(zc[h][i][j]==costw[h][wfl[i][j]]);
 // all planes in reduced echelon form
 planes.clear();
 for(int p1=0;p1<8;p1++)for(int p2=p1+1;p2<8;p2++){
  vector<pair<int,int>> fr;
  for(int col=p1+1;col<8;col++)if(col!=p2)fr.push_back({0,col});
  for(int col=p2+1;col<8;col++)fr.push_back({1,col});
  for(int x=0;x<(1<<fr.size());x++){
   int row[2]={1<<p1,1<<p2};
   for(size_t t=0;t<fr.size();t++)if(x>>t&1)row[fr[t].first]|=1<<fr[t].second;
   planes.push_back({row[0],row[1]});
  }
 }
 assert(planes.size()==10795);
 for(int w=0;w<(1<<15);w++){
  int r[6]={},b[6]={},a=0,h=w;
  for(int i=1;i<6;i++){
   r[i]=h&((1<<i)-1);h>>=i;
   for(int z=r[i];z;z&=z-1) r[__builtin_ctz(z)]|=1<<i;
  }
  for(int z:r)while(z){
   int k=__builtin_ctz(z);
   if(!b[k]){b[k]=z;a++;break;}
   z^=b[k];
  }
  rank6[w]=a;
 }
 // all four-dimensional row spaces in reduced echelon form
 vols.clear();volrows.clear();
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
   volrows.push_back({row[0],row[1],row[2],row[3]});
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
// Signature of a candidate K: the floor for the inactive even weight, the eight floors for
// the odd weights, and the least cost.  The sections in the mask heavy are known to have
// weight at least 24.  Returns false when the least cost exceeds cap.
static bool signature(L K,const L *g,const int *r,int cap,int *sig,int heavy){
 int tot=0,rest=72*__builtin_popcount(heavy);
 for(int j=0;j<8;j++){
  int q=rankscore(K^g[j]),w=wfl[q>>5][q&31];
  if(heavy>>j&1){
   rest-=72;
   if(w<24)w=q?24:32;                           // a cubic word of positive weight has at least 32
  }
  tot+=costw[r[j]][w];
  if(tot+rest>cap)return false;
  sig[1+j]=w;
 }
 int q=rankscore(K);
 sig[0]=wfl[q>>5][q&31];
 sig[9]=tot;
 return true;
}
static L volume4(int a,int b,int c,int d){     // the product of four linear forms
 int row[4]={a,b,c,d};L v=0;
 for(int s=0;s<70;s++)if(det4(row,list4[s]))v|=L(1)<<num[255^list4[s]];
 return v;
}
// For D in the stored indexing: bits[a] is the set of all linear forms l with D a l = 0.
static void kernels(L D,U bits[256][4]){
 int con[28]={};                                // contractions by two coordinates
 for(int t=0;t<70;t++)if(D>>t&1){
  int d=list4[t];
  for(int u=0;u<28;u++)if((d&list2[u])==list2[u])con[u]^=1<<num[d^list2[u]];
 }
 for(int a=1;a<256;a++){
  int c[8],comb[8];
  for(int k=0;k<8;k++){
   int v=0;
   for(int t=a;t;t&=t-1){int l=__builtin_ctz(t);if(l!=k)v^=con[num[(1<<k)|(1<<l)]];}
   c[k]=v;comb[k]=1<<k;
  }
  int piv[28];for(int &x:piv)x=-1;
  int ker[8],nk=0;
  for(int k=0;k<8;k++){
   int v=c[k],w=comb[k];
   while(v){
    int h=31-__builtin_clz(v);
    if(piv[h]<0){piv[h]=k;break;}
    v^=c[piv[h]];w^=comb[piv[h]];
   }
   if(!v)ker[nk++]=w;
   c[k]=v;comb[k]=w;
  }
  U *m=bits[a];m[0]=m[1]=m[2]=m[3]=0;
  for(int x=0;x<(1<<nk);x++){
   int v=0;for(int t=x;t;t&=t-1)v^=ker[__builtin_ctz(t)];
   m[v>>6]|=U(1)<<(v&63);
  }
  assert(m[a>>6]>>(a&63)&1);
 }
}
static long long stat[4];
extern "C" long long getstat(int i){ return stat[i]; }
// All fourth parts abw on the plane a,b with w of rank 2 or 4, added to base.
template<class F> static void planeforms(int a,int b,F f){
 int basis[8],nb=0,red[8]={},top[8];
 auto add=[&](int v){
  int w=v;
  for(int k=0;k<nb;k++)if(w>>top[k]&1)w^=red[k];
  if(!w)return;
  red[nb]=w;top[nb]=31-__builtin_clz(w);basis[nb]=v;nb++;
 };
 add(a);add(b);
 assert(nb==2);
 for(int c=0;c<8&&nb<8;c++)add(1<<c);
 assert(nb==8);
 L pr[15];int n=0;
 for(int k=1;k<6;k++)for(int l=0;l<k;l++)pr[n++]=volume4(basis[0],basis[1],basis[2+k],basis[2+l]);
 L v=0;
 for(int w=1;w<(1<<15);w++){
  int gray=w^(w>>1);
  v^=pr[__builtin_ctz(w)];
  if(rank6[gray]<=4)f(v);
 }
}
// The candidates without a section of weight at most 16, in which at least tmin sections
// have weight 24.  filter=false skips the plane test and uses every step-th plane only.
template<class F> static void family24(const L *g,int tmin,bool filter,int step,F tryK){
 static U N[8][256][4];
 for(int i=0;i<=8-tmin;i++){                    // the pivot: one of these sections has weight 24
  bool zero[8];
  for(int j=0;j<8;j++){
   zero[j]=g[i]==g[j];
   if(!zero[j])kernels(g[i]^g[j],N[j]);
  }
  for(size_t t=0;t<planes.size();t+=step){
   int a=planes[t][0],b=planes[t][1];
   // sections that can have two linear factors together with the pivot on this plane
   int good=0,ok=0;
   for(int j=0;j<8;j++){
    int cnt=4;
    if(!zero[j]){cnt=0;for(int u=0;u<4;u++)cnt+=__builtin_popcountll(N[j][a][u]&N[j][b][u]);}
    if(cnt>=4){good++;ok|=1<<j;}
   }
   bool pass=good>=tmin;
   if(filter&&!pass)continue;
   stat[0]++;
   planeforms(a,b,[&](L v){
    stat[1]++;
    L K=g[i]^v;int bad=0;
    for(int j=0;j<8&&bad<=8-tmin;j++)if(j!=i){
     int q=rankscore(K^g[j]);
     if(wfl[q>>5][q&31]>24||!q)bad++;
     else if(!filter)assert(ok>>j&1);           // the plane test never rejects such a section
    }
    if(bad>8-tmin)return;
    assert(pass);
    stat[2]++;
    tryK(K);
   });
  }
 }
}
// The distinct signatures of all candidates of cost at most cap for the sections with fourth
// parts K+g[i] and half-ranks r[i]. Complete through 623, also at 624
// when a rank-eight polar forces extra cost at weights 16, 24 or 28 (top680.md).
//   some section zero, or two sections zero or a volume                       (any cap)
//   one section a volume and all others of weight at least 24                 (cap from 552)
//   no weight below 24 and at least 8, 7, 6 or 5 sections of weight 24             (cap from 576, 588, 600, 612)
static int core(const L *g,const int *r,int cap,int *out,int maxout){
 assert(cap<=623 || (cap==624 && find(r,r+8,4)!=r+8));
 int countcap=min(cap,623);  // Only for counting labels of weight 24.
 set<array<int,10>> seen;
 array<int,10> s;
 auto tryK=[&](L K,int heavy){ if(signature(K,g,r,cap,s.data(),heavy))seen.insert(s); };
 for(int i=0;i<8;i++)tryK(g[i],0);
 for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){
  L D=g[i]^g[j];
  if(!D){
   bool first=true;                              // use each repeated value once
   for(int k=0;k<i;k++)if(g[k]==g[i])first=false;
   for(int k=i+1;k<j;k++)if(g[k]==g[i])first=false;
   if(first)for(L v:vols)tryK(g[i]^v,0);
   continue;
  }
  int w=rankscore(D);
  if((w&31)>12)continue;                         // not a sum of two volumes, ranks are subadditive
  for(L v:vols)if(findvol(D^v)>=0)tryK(g[i]^v,0);
 }
 if(cap>=552){
  // Section i has weight 16 and fourth part V.  The others cost at least 72 each, and at
  // least 84 unless the weight is 24, so at least t of them have weight 24.  Such a section
  // has two linear factors l' with D l l' = 0 for every factor l of V.
  static U N[8][256][4];
  int t=7-(countcap-552)/12;
  for(int i=0;i<8;i++){
   for(int j=0;j<8;j++)if(g[j]!=g[i])kernels(g[i]^g[j],N[j]);
   for(size_t x=0;x<vols.size();x++){
    const auto &w=volrows[x];
    int good=0;
    for(int j=0;j<8;j++)if(g[j]!=g[i]){
     int cnt=0;
     for(int u=0;u<4;u++)cnt+=__builtin_popcountll(N[j][w[0]][u]&N[j][w[1]][u]&N[j][w[2]][u]&N[j][w[3]][u]);
     good+=cnt>=4;
    }
    if(good<t)continue;
    stat[3]++;
    tryK(g[i]^vols[x],255^(1<<i));
   }
  }
 }
 if(cap>=576)family24(g,8-(countcap-576)/12,true,1,[&](L K){tryK(K,255);});
 if(int(seen.size())>maxout)return -1;
 int n=0;
 for(auto &q:seen){for(int t=0;t<10;t++)out[10*n+t]=q[t];n++;}
 return n;
}
// p: the eight polars of one cut.
extern "C" int joint(const int *p,int cap,int *out,int maxout){
 L g[8];int r[8];
 for(int i=0;i<8;i++){g[i]=divsq(p[i]);r[i]=half(p[i]);}
 return core(g,r,cap,out,maxout);
}
// The same for eight fourth forms given by two words each, all of half-rank three.
extern "C" int jointforms(const U *f,int cap,int *out,int maxout){
 L g[8];int r[8];
 for(int i=0;i<8;i++){g[i]=L(f[2*i])|L(f[2*i+1])<<64;r[i]=3;}
 return core(g,r,cap,out,maxout);
}
// Control: the weight-24 family without the plane test on every step-th plane.  The
// assertions inside fail if the plane test would reject a plane or a section that occurs.
extern "C" long long unfiltered(const int *p,int tmin,int step){
 L g[8];
 for(int i=0;i<8;i++)g[i]=divsq(p[i]);
 long long before=stat[2];
 family24(g,tmin,false,step,[&](L){});
 return stat[2]-before;
}
// Accessors for the controls.
extern "C" void getvol(int i,U *out){ out[0]=U(vols[i]);out[1]=U(vols[i]>>64); }
extern "C" void getdivsq(int p,U *out){ L v=divsq(p);out[0]=U(v);out[1]=U(v>>64); }
extern "C" int ranks(int p,int q){ return rankscore(divsq(p)^divsq(q)); }
