// Classify ten-bit quartics of weight 292 with fourth part the divided square.
// Four-section enumeration of check_form288.cpp at total 292, with the third
// eight-bit normal form of sections292.cpp. See form292.md.
// With -DDISCOVER the program does not read model292.hpp. It collects classes
// and prints representatives in the format of that file.
// The total CAP292 and the model file can be replaced, see check_form296.cpp.
// With -DOMIT292=k class k is left out of the list, and the scan must abort.
// With -DDISCOVER -DCOMPARE292 the classes found without the list are compared with
// the list at the end: each listed word must be equivalent to exactly one class found.
// Compile with g++ -std=c++17 -O3 beside sections292.cpp. Keep assertions enabled.
#ifndef SECTION_LIGHT
#define SECTION_LIGHT 62
#endif
#include "sections292.cpp"

using Arr=array<int,256>;
using Word=array<int,1024>;
int nreps=0;
long lightsets[4],fullscans[4];
// Walsh transforms indexed by ten-bit masks.
void walsh(Word& f){
 for(int p=1;p<1024;p*=2)for(int i=0;i<1024;i++)if(!(i&p)){
  int a=f[i], b=f[i+p];f[i]=a+b;f[i+p]=a-b;
 }
}
int pairing(int x,int y){return par((((x&341)<<1)^((x&682)>>1))&y);}
inline int q10(int x){return __builtin_parity(x&(x>>1)&341);}
inline int gamma10(int x){return (__builtin_popcount(x&(x>>1)&341)>>1)&1;}

#ifndef CAP292
#define CAP292 292
#endif
const int CAP=CAP292;
#if !defined(DISCOVER)||defined(COMPARE292)
#ifndef MODEL_HEADER292
#define MODEL_HEADER292 "model292.hpp"
#endif
#include MODEL_HEADER292
#endif

const int DMAX=256;   // bound for the magnitude of a signed transform value
// A reference word given by its signed transform, with an affine frame
// chosen by increasing multiplicity of the transform values.
struct Ref {
 int z[11],pair[10][10],v[10];
 Word f,full;
 void init(const Word& t){
  full=t;
  int H[2*DMAX+1]={};
  for(int i=0;i<1024;i++){assert(abs(t[i])<=DMAX);H[DMAX+t[i]]++;}
  int ids[1024];iota(ids,ids+1024,0);
  sort(ids,ids+1024,[&](int a,int b){
   int r=t[a]+DMAX,s=t[b]+DMAX;
   return H[r]==H[s]?(r==s?a<b:r<s):H[r]<H[s];
  });
  int o=ids[0];z[0]=t[o];
  static int sub[1024]; bool seen[1024]={};
  sub[0]=o;seen[o]=true;
  for(int i=0,j=1;i<10;i++){
   while(seen[ids[j]])++j;
   z[i+1]=t[ids[j]];
   v[i]=ids[j]^o;
   for(int k=0;k<i;k++)pair[i][k]=pairing(v[i],v[k]);
   for(int k=0;k<(1<<i);k++)seen[sub[k+(1<<i)]=sub[k]^v[i]]=true;
  }
  for(int i=0;i<1024;i++)f[i]=t[sub[i]];
 }
};
// Signed transform of a truth table in the standard paired coordinates.
Word signedTransform(const Word& B){
 Word t;
 for(int i=0;i<1024;i++)t[i]=B[i]*(1-2*q10(i));
 walsh(t);
 for(int i=0;i<1024;i++)t[i]*=(1-2*q10(i));
 return t;
}
// Search for an affine isometry of the dual space carrying the reference frame
// to points of g with the same values. Success verifies all 1024 values and
// the pairing matrix of the ten difference vectors.
struct MatchTen {
 const Word& g;
 const Ref& r;
 int sub[1024],v[10];
 vector<int> pos[2*DMAX+1];
 bool extend(int i){
  if(i==10)return true;
  int h=r.z[i+1]+DMAX;
  for(int p:pos[h]){
   int w=p^sub[0];
   bool good=true;
   for(int k=0;k<i;k++)if(pairing(w,v[k])!=r.pair[i][k]){good=false;break;}
   if(!good)continue;
   v[i]=w;
   int n=1<<i;
   for(int k=0;k<n;k++){
    int x=sub[k]^w;
    if(g[x]!=r.f[n+k]){good=false;break;}
    sub[n+k]=x;
   }
   if(good&&extend(i+1))return true;
  }
  return false;
 }
 bool run(){
  for(int i=0;i<1024;i++){
   int k=g[i]+DMAX;
   assert(k>=0&&k<=2*DMAX);
   pos[k].push_back(i);
  }
  int h=r.z[0]+DMAX;
  for(int p:pos[h]){
   sub[0]=p;
   if(extend(0)){
    // Independent final verification of the affine isometry.
    bool used[1024]={};
    for(int j=0;j<1024;j++){
     int t=sub[0];
     for(int k=0;k<10;k++)if(j>>k&1)t^=v[k];
     assert(t==sub[j]&&!used[t]&&g[t]==r.f[j]);used[t]=true;
    }
    for(int a=0;a<10;a++)for(int b=0;b<a;b++)assert(pairing(v[a],v[b])==r.pair[a][b]);
    return true;
   }
  }
  return false;
 }
};

long long moment(const Word& a){
 long long s=0;
 for(int x:a){long long y=x*x;s+=y*y+x*y;}
 return s;
}
vector<Ref> models;          // index 0 unused
vector<long> tally;
map<long long,vector<int>> pk;
#ifdef DISCOVER
void prepare(){models.emplace_back();tally.push_back(0);}
#else
void prepare(){
 models.resize(NCL292+1);tally.assign(NCL292+1,0);
 for(int id=1;id<=NCL292;id++){
#ifdef OMIT292
  if(id==OMIT292)continue;       // negative control: an incomplete list must abort the scan
#endif
  Word B;int w=0;
  for(int x=0;x<1024;x++){B[x]=B292(id,x);w+=B[x];assert(q292(x)==q10(x));}
  assert(w==CAP);
  models[id].init(signedTransform(B));
  long long k=moment(models[id].full);
  // The invariant separates the representatives, except where an exhaustive
  // search shows that no affine isometry carries one signed transform to the other.
  for(int other:pk[k]){
   MatchTen u{models[id].full,models[other],{},{},{}};
   assert(!u.run());
   cout<<"Classes "<<other<<" and "<<id<<" share the invariant "<<k
       <<" and are separated by exhaustive search"<<endl;
  }
  pk[k].push_back(id);
 }
}
#endif
void verify(const Word& f){
 long long key=moment(f);
#ifdef DISCOVER
 for(int m:pk[key]){
  MatchTen u{f,models[m],{},{},{}};
  if(u.run()){tally[m]++;return;}
 }
 models.emplace_back();models.back().init(f);tally.push_back(1);
 pk[key].push_back((int)models.size()-1);
 cerr<<"new class "<<models.size()-1<<" key "<<key<<endl;
#else
 auto it=pk.find(key);
 if(it==pk.end()){cerr<<"Unknown invariant "<<key<<endl;abort();}
 for(int m:it->second){
  MatchTen u{f,models[m],{},{},{}};
  if(u.run()){tally[m]++;return;}
 }
 cerr<<"Mismatch at invariant "<<key<<endl;abort();
#endif
}
Arr bsign(int sp,int b,Hit X){
  Arr t;
  int h[4]={X.a,X.b,X.c,X.a^X.b^X.c};
  for(int x=0;x<256;x++){
    int s=0;
    for(int k=0;k<4;k++){
      int a0=((k&1)?b:0)^((k&2)?sp:0)^((k==3)?q6:0)^q6;
      s+=H[X.u^a0][(x&63)^h[k]]*(X.k>>k&1?-1:1)*(k==3?-1:1)*(par(k&(x>>6))?-1:1);
    }
    t[x]=(16-s*(q(x)?-1:1))/2;
  }
  return t;
}
void candidate(const Arr&a,const Arr&b,const Arr&c,const Arr&d){
 Word f;
 for(int k=0;k<256;k++){
  int x=a[k],y=b[k],z=c[k],w=d[k];
  f[k]=x+y+z-w;f[k+256]=x-y+z+w;f[k+512]=x+y-z+w;f[k+768]=-x+y+z+w;
 }
 verify(f);
}
namespace section_cache {
using Hist=array<int,129>;
Hist histogram(const Arr& f){
 Hist h{};
 for(int v:f){assert(abs(v)<=64);h[v+64]++;}
 return h;
}
map<Hist,vector<Arr>> prior;
// Find any affine isometry preserving the signed transforms, or return false.
// A failed search simply means the full section computation is done.
struct Match{
 const Arr& source;
 const Arr& target;
 const Hist& hist;
 int x[256],y[256],dx[8],dy[8],budget=60000;
 vector<int> pos[129];
 bool extend(int i){
  if(i==8)return true;
  const int n=1<<i;
  for(int v:pos[source[x[n]]+64]){
   if(--budget<0)return false;
   dy[i]=v^y[0];
   bool ok=true;
   for(int j=0;j<i;j++)if(pairing(dx[i],dx[j])!=pairing(dy[i],dy[j])){ok=false;break;}
   if(!ok)continue;
   for(int j=0;j<n;j++){
    y[n+j]=y[j]^dy[i];
    if(source[x[n+j]]!=target[y[n+j]]){ok=false;break;}
   }
   if(ok&&extend(i+1))return true;
  }
  return false;
 }
 bool run(){
  for(int i=0;i<256;i++)pos[target[i]+64].push_back(i);
  int id[256];iota(id,id+256,0);
  sort(id,id+256,[&](int a,int b){
   int j=source[a]+64,k=source[b]+64;
   return hist[j]==hist[k]?j<k:hist[j]<hist[k];
  });
  bool seen[256]={};seen[x[0]=id[0]]=true;
  for(int i=0,j=1;i<8;i++){
   while(seen[id[j]])j++;
   dx[i]=x[0]^id[j];
   for(int k=0;k<(1<<i);k++) seen[x[k+(1<<i)]=x[k]^dx[i]]=true;
  }
  for(int z:pos[source[x[0]]+64]){
   y[0]=z;
   if(extend(0)){
    bool used[256]={};
    for(int j=0;j<256;j++){
     assert(!used[y[j]]&&source[x[j]]==target[y[j]]);
     used[y[j]]=true;
     int s=x[0],t=y[0];
     for(int k=0;k<8;k++)if(j>>k&1){s^=dx[k];t^=dy[k];}
     assert(s==x[j]&&t==y[j]);
    }
    return true;
   }
  }
  return false;
 }
};
int computed=0;
bool matched(Arr f){
 auto h=histogram(f);
 auto& vv=prior[h];
 for(const auto& g:vv)if(Match{f,g,h}.run())return true;
 vv.push_back(f);
 computed++;
 return false;
}
}

// Encode each quadratic correction by 28 polar bits, 8 linear bits and a constant.
using mask=unsigned long long;
mask encode(Hit W){
 return W.polar() | (mask(W.a)<<28) | (mask(par(W.k&3))<<34)
                  | (mask(par(W.k&5))<<35) | (mask(W.k&1)<<36);
}
mask evalbits(int x){
 mask m=(1ULL<<36)|(mask(x)<<28);
 for(int i=0;i<15;i++)m|=mask((x&pairs[i])==pairs[i])<<i;
 if(x&64)m|=mask(x&63)<<15;
 if(x&128)m|=mask(x&63)<<21;
 if((x&192)==192)m|=1<<27;
 return m;
}
int coord(int i){
 return i<15?pairs[i]:i<21?64|(1<<(i-15)):i<27?128|(1<<(i-21)):i==27?192:i<36?(1<<(i-28)):0;
}
// Linear substitution on quadratic truth tables by differences at the origin.
// Build the 37 columns in five blocks for repeated application.
struct Action{
 mask tab[5][256];
 void build(int v,int s){
   mask col[40]={};
   for(int k=0;k<37;k++){
     int t=coord(k);
     mask row=evalbits(tr(0,v)^s);
     for(int y=t;y;y=(y-1)&t)row^=evalbits(tr(y,v)^s);
     for(int j=0;j<37;j++)col[j]|=((row>>j)&1)<<k;
   }
   for(int i=0;i<5;i++){
      tab[i][0]=0;
      for(int j=1;j<256;j++)tab[i][j]=tab[i][j^lo(j)]^col[8*i+__builtin_ctz(j)];
   }
 }
 mask operator()(mask u)const{
   return tab[0][u&255]^tab[1][u>>8&255]^tab[2][u>>16&255]^tab[3][u>>24&255]^tab[4][u>>32];
 }
};
// Truth table of the eight-bit section selected by a hit.
array<int,256> sectionBits(int sp,int d,int b,Hit W){
  array<int,256> bits;int weight=0;
  for(int x=0;x<256;x++){
    int m=C(x)^__builtin_parityll(encode(W)&evalbits(x));
    for(int u=d;u;u^=lo(u)){
       int t=triples[__builtin_ctz(u)];m^=((x&t)==t);
    }
    if(x&64)for(int u=b;u;u^=lo(u)){
       int t=pairs[__builtin_ctz(u)];m^=((x&t)==t);
    }
    if(x&128)for(int u=sp;u;u^=lo(u)){
       int t=pairs[__builtin_ctz(u)];m^=((x&t)==t);
    }
    bits[x]=m;weight+=m;
  }
  assert(weight==W.w);
  return bits;
}
// Keep only affine transvections preserving the first section as a word.
vector<Action> preserves(int sp,int d,int b,Hit W){
  auto bits=sectionBits(sp,d,b,W);
  vector<Action> out;
  for(int v=1;v<256;v++)for(int s=0;s<256;s++){
    bool ok=true;
    for(int x=0;x<256;x++)if(bits[x]!=bits[tr(x,v)^s]){ok=false;break;}
    if(ok){
       out.emplace_back();out.back().build(v,s);
    }
  }
  return out;
}
long records=0,streamed=0;
const int STORE_CUT=100;
void classify(int split,int d,int b){
 const int sp=AMASK[split];
 static int last=-1;
 static bool once=(prepare(),true); (void)once;
 if(last!=d){prep(d);last=d;}
 auto v=scan(sp,b,SECTION_LIGHT);
 if(v.empty())return;
 nreps++;lightsets[split]++;
 {
  // Direct check of the lightest section: its truth table from the monomials
  // has the stated weight, and bsign is its signed transform.
  auto bits=sectionBits(sp,d,b,v.front());
  Arr t=bsign(sp,b,v.front());
  for(int a=0;a<256;a++){
   int sum=0;
   for(int x=0;x<256;x++)if(bits[x])sum+=(q(x)^par(a&x))?-1:1;
   assert(t[a]==(q(a)?-sum:sum));
  }
 }
 if(section_cache::matched(bsign(sp,b,v.front())))return;
 fullscans[split]++;
 cerr<<"full scan "<<section_cache::computed<<": split "<<split<<" d "<<d<<" b "<<b<<" lightest "<<v[0].w<<endl;
 // Sections through weight STORE_CUT are kept in memory. Heavier ones can only be third
 // sections. They are visited by a second pass of the scan and are not stored.
 const int full=(CAP-2*v[0].w)/2,stored=min(full,STORE_CUT);
 auto W=scan(sp,b,stored);
 assert(stored==full||3*(stored+1)+W[0].w>CAP);       // second sections are stored
 size_t seconds=0;
 while(seconds<W.size()&&W[0].w+3*W[seconds].w<=CAP)seconds++;
 vector<Arr> saved(max(seconds,min(size_t(50000),W.size())));
 Arr large;
 vector<bool> done(W.size());
 auto get=[&](int i)->const Arr&{
  if(i>=(int)saved.size()){large=bsign(sp,b,W[i]);return large;}
  if(!done[i])saved[i]=bsign(sp,b,W[i]),done[i]=true;
  return saved[i];
 };
 for(int i=0;i<(int)W.size()&&W[i].w<=SECTION_LIGHT;i++){
  auto G=preserves(sp,d,b,W[i]);
  auto x=encode(W[i]);
  // Index second sections by their difference from the fixed first one.
  unordered_map<mask,int> ids;
  vector<int> reps;
  for(int j=0;j<(int)W.size()&&W[i].w+3*W[j].w<=CAP;j++)if(W[j].w>=W[i].w){
    bool inserted=ids.emplace(encode(W[j])^x,j).second;assert(inserted);
    reps.push_back(j);
  }
  vector<char> donej(W.size());
  int jj=0; long long kk=0;
  for(int j:reps)if(!donej[j]){
   jj++;
   mask y=x^encode(W[j]);
   vector<mask> orb={y};
   donej[j]=1;
   vector<const Action*> Stab;
   for(auto& g:G)if(g(y)==y)Stab.push_back(&g);
   // Cover the entire orbit of the second section.
   for(int a=0;a<(int)orb.size();a++)for(auto&g:G){
     mask z=g(orb[a]);int t=ids.at(z);
     assert(W[t].w==W[j].w);
     if(!donej[t]){donej[t]=1;orb.push_back(z);}
   }
   auto& X=W[i];auto& Y=W[j];
   assert(j<(int)saved.size());
   // Third section Z, with index k in the stored list or k=-1 when it is not stored.
   auto third=[&](const Hit& Z,int k){
    mask yz=encode(Z)^x;
    // For the third section, prune only on a strictly smaller image.
    for(auto g:Stab)if((*g)(yz)<yz)return;
    kk++;
    int low=Z.w,high=CAP-X.w-Y.w-Z.w;
    int p=(q6|(1<<27))^X.polar()^Y.polar()^Z.polar();
    int u=p&32767, v=u^b, w=u^sp, r=v^sp^q6;
    int a=p>>15&63,c=p>>21&63,h=p>>27;
    if(mx[u]+mx[v]+mx[w]+mx[r]<256-2*high)return;
    Arr local;const Arr* zs=nullptr;
    for(int l=0;l<64;l++){
     int y=H[u][l],z=H[v][l^a],e=H[w][l^c],f=(h?-1:1)*H[r][l^a^c];
     int z0=0;
     for(int m:{y+z+e+f,y-z+e-f,y+z-e-f,y-z-e+f}){
       for(int flip=0;flip<2;flip++){
       int t=(256-(flip?-m:m))/2;
       if(t>=low&&t<=high){
        int s=CAP-high+t;
        if(s==CAP){
          int sign=(h?8:0)^(z0&1?10:0)^(z0&2?12:0)^(flip?15:0);
          if(!zs){
           if(k>=0&&k<(int)saved.size())zs=&get(k);
           else{local=bsign(sp,b,Z);zs=&local;}
          }
          candidate(get(i),get(j),*zs,bsign(sp,b,{t,u,l,l^a,l^c,sign}));
          records++;
        }
       }
       }
       z0++;
     }
    }
   };
   for(int k=0;k<(int)W.size()&&X.w+Y.w+2*W[k].w<=CAP;k++){
    if(W[k].w<Y.w)continue;
    third(W[k],k);
   }
   if(stored<full&&X.w+Y.w+2*(stored+1)<=CAP){
    streamed++;
    scanEach(sp,b,(CAP-X.w-Y.w)/2,[&](const Hit& Z){if(Z.w>stored)third(Z,-1);});
   }
  }
  cerr<<"progress "<<nreps<<" wt "<<W[i].w<<" gens "<<G.size()<<" j "<<jj<<" k "<<kk<<" records "<<records<<" streamed "<<streamed<<endl;
 }
}
void totals(){
 cout<<"Parameter sets with a section through "<<SECTION_LIGHT<<":";
 for(int f=0;f<SECTION_FORMS;f++)cout<<" "<<lightsets[f];
 cout<<endl;
 cout<<"Covered "<<nreps<<" parameter sets by "<<section_cache::computed<<" section scans"<<endl;
 cout<<"Section scans started in the "<<(SECTION_FORMS==3?"three":"four")<<" normal forms:";
 long started=0;
 for(int f=0;f<SECTION_FORMS;f++){cout<<" "<<fullscans[f];started+=fullscans[f];}
 cout<<endl;
 assert(started==section_cache::computed);
 // Through weight 62 every light section of the later normal forms is affinely
 // equivalent to one of the first form.
 if(SECTION_LIGHT==62)assert(fullscans[0]==section_cache::computed);
 for(int m=1;m<(int)models.size();m++)cout<<"Class "<<m<<", records "<<tally[m]<<endl;
#ifdef DISCOVER
 // Print representatives: monomials of degree at most three added to the fourth part.
 cout<<"// representatives"<<endl;
 for(int m=1;m<(int)models.size();m++){
  Word t=models[m].full;
  for(int i=0;i<1024;i++)t[i]*=(1-2*q10(i));
  walsh(t);
  Word B;int w=0;
  for(int i=0;i<1024;i++){
   int v=t[i]*(1-2*q10(i));
   assert(v==0||v==1024);B[i]=v/1024;w+=B[i];
  }
  assert(w==CAP);
  Word anf=B;
  for(int p=1;p<1024;p*=2)for(int i=0;i<1024;i++)if(i&p)anf[i]^=anf[i^p];
  cout<<" {";
  bool first=true;
  for(int i=0;i<1024;i++){
   int c=anf[i];
   if(wt(i)>4)assert(!c);
   else if(wt(i)==4){
    int whole=i&(i>>1)&341;
    assert(c==(wt(whole)==2));
   }else if(c){cout<<(first?"":",")<<i;first=false;}
  }
  cout<<(first?"":",")<<"-1},"<<endl;
 }
#ifdef COMPARE292
 {
  assert((int)models.size()-1==NCL292);
  vector<int> hit(models.size());
  for(int id=1;id<=NCL292;id++){
   Word B;
   for(int x=0;x<1024;x++)B[x]=B292(id,x);
   Word t=signedTransform(B);
   int found=0;
   for(int m:pk[moment(t)]){
    MatchTen u{t,models[m],{},{},{}};
    if(u.run()){hit[m]++;found++;}
   }
   assert(found==1);
  }
  for(int m=1;m<(int)models.size();m++)assert(hit[m]==1);
  cout<<"The "<<NCL292<<" classes found without the list are the listed ones"<<endl;
 }
#endif
#else
 assert(nreps==EXPECTED_SETS292&&section_cache::computed==EXPECTED_SCANS292);
 // Every listed class occurs among the records.
 for(int m=1;m<(int)models.size();m++)assert(tally[m]>0);
#endif
}
