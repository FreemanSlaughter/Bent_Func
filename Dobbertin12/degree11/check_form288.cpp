// Classify sections of weight 288 by signed transform comparison.
#define TEN_SECTIONS
#include "check_quartic8.cpp"

using Arr=array<int,256>;
using Word=array<int,1024>;
int nreps=0;
// Walsh transforms indexed by ten-bit masks.
void walsh(Word& f){
 for(int p=1;p<1024;p*=2)for(int i=0;i<1024;i++)if(!(i&p)){
  int a=f[i], b=f[i+p];f[i]=a+b;f[i+p]=a-b;
 }
}
int pairing(int x,int y){return par((((x&341)<<1)^((x&682)>>1))&y);}


#include "model288.hpp"

constexpr int NCL=16;
struct Ref {
 int z[11],pair[10][10],v[10];
 Word f;
 void init(int id){
  Word t;int H[257]={};
  int wt=0;
  for(int i=0;i<1024;i++){
   int b=B288(id,i);
   t[i]=b*(1-2*q288(i));wt+=b;
  }
  assert(wt==288);
  walsh(t);
  for(int i=0;i<1024;i++){
   t[i]*=(1-2*q288(i));
   assert(abs(t[i])<=128);H[128+t[i]]++;
  }
  int ids[1024];iota(ids,ids+1024,0);
  sort(ids,ids+1024,[&](int a,int b){
   int r=t[a]+128,s=t[b]+128;
   return H[r]==H[s]?r<s:H[r]<H[s];
  });
  int o=ids[0];z[0]=t[o];
  int sub[1024]={o}; bool seen[1024]={};
  seen[o]=true;
  for(int i=0,j=1;i<10;i++){
   while(seen[ids[j]])++j;
   z[i+1]=t[ids[j]];
   v[i]=ids[j]^o;
   for(int k=0;k<i;k++)pair[i][k]=pairing(v[i],v[k]);
   for(int k=0;k<(1<<i);k++)seen[sub[k+(1<<i)]=sub[k]^v[i]]=true;
  }
  for(int i=0;i<1024;i++)f[i]=t[sub[i]];
  cerr<<"model "<<id<<" pivots";
  for(int i:z){cerr<<" "<<i;assert(H[i+128]<=64);}
  cerr<<endl;
 }
} models[NCL+1];
struct Match288 {
 const Word& g;
 const Ref& r;
 int sub[1024],v[10],count[257]={},pos[257][1024];
 bool extend(int i){
  if(i==10)return true;
  int h=r.z[i+1]+128;
  for(int j=0;j<count[h];j++){
   int w=pos[h][j]^sub[0];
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
   int a=g[i];
   {
    int k=a+128;
    assert(k>=0&&k<=256&&count[k]<1024);
    pos[k][count[k]++]=i;
   }
  }
  int h=r.z[0]+128;
  for(int i=0;i<count[h];i++){
   sub[0]=pos[h][i];
   if(extend(0))return true;
  }
  return false;
 }
};

long tally[NCL+1];
long long moment(const Word& a){
   long long s=0;
   for(int x:a){long long y=x*x;s+=y*y+x*y;}
   return s;
}
map<long long,int> pk;
void prepare(){
 for(int i=1;i<=NCL;i++){
  models[i].init(i);
  long long k=moment(models[i].f);assert(!pk.count(k));pk[k]=i;
 }
}
void verify(int,const Word& f){
 int m=pk.at(moment(f));
 Match288 u{f,models[m]};
 if(!u.run()){
  cerr<<"Mismatch "<<m<<" at "<<tally[m]<<endl;
  for(int i:f)cerr<<i<<" ";
  cerr<<endl;abort();
 }
 tally[m]++;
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
void candidate(int id,const Arr&a,const Arr&b,const Arr&c,const Arr&d){
 Word f;
 for(int k=0;k<256;k++){
  int x=a[k],y=b[k],z=c[k],w=d[k];
  f[k]=x+y+z-w;f[k+256]=x-y+z+w;f[k+512]=x+y-z+w;f[k+768]=-x+y+z+w;
 }
 verify(id,f);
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
// Keep only affine transvections preserving the first section as a word.
vector<Action> preserves(int sp,int d,int b,Hit W){
  int bits[256],weight=0;
  for(int x=0;x<256;x++){
    int m=C(x)^__builtin_parityll(encode(W)&evalbits(x));
    for(int u=d;u;u^=lo(u)){
       int t=triples[__builtin_ctz(u)];m^=((x&t)==t);
    }
    if(x&64)for(int u=b;u;u^=lo(u)){
       int t=pairs[__builtin_ctz(u)];m^=((x&t)==t);
    }
    if(x&128)m^=sp&&((x&3)==3);
    bits[x]=m;weight+=m;
  }
  assert(weight==W.w);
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
const int cap=288;
void classify(int sp,int d,int b){
 static int last=-1;
 static bool once=(prepare(),true); (void)once;
 if(last!=d){prep(d);last=d;}
 auto v=scan(sp,b,62);
 if(v.empty())return;
 nreps++;
 if(section_cache::matched(bsign(sp,b,v.front())))return;
 auto W=scan(sp,b,(cap-2*v[0].w)/2);
 vector<Arr> saved(min(size_t(50000),W.size()));
 Arr large;
 vector<bool> done(W.size());
 auto get=[&](int i)->const Arr&{
  if(i>=(int)saved.size()){large=bsign(sp,b,W[i]);return large;}
  if(!done[i])saved[i]=bsign(sp,b,W[i]),done[i]=true;
  return saved[i];
 };
 for(int i=0;i<(int)W.size()&&W[i].w<=62;i++){
  auto G=preserves(sp,d,b,W[i]);
  auto x=encode(W[i]);
  // Index second sections by their difference from the fixed first one.
  unordered_map<mask,int> ids;
  vector<int> reps;
  for(int j=0;j<(int)W.size()&&W[i].w+3*W[j].w<=cap;j++)if(W[j].w>=W[i].w){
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
   for(int k=0;k<(int)W.size()&&W[i].w+W[j].w+2*W[k].w<=cap;k++){
    if(W[k].w<W[j].w)continue;
    mask yz=encode(W[k])^x;
    // For the third section, prune only on a strictly smaller image.
    bool skip=false;
    for(auto g:Stab)if((*g)(yz)<yz){skip=true;break;}
    if(skip)continue;
    kk++;
    assert(j<(int)saved.size());
    auto& X=W[i];auto& Y=W[j];auto& Z=W[k];
    int low=Z.w,high=cap-X.w-Y.w-Z.w;
    int p=(q6|(1<<27))^X.polar()^Y.polar()^Z.polar();
    int u=p&32767, v=u^b, w=u^sp, r=v^sp^q6;
    int a=p>>15&63,c=p>>21&63,h=p>>27;
    if(mx[u]+mx[v]+mx[w]+mx[r]<256-2*high)continue;
    for(int l=0;l<64;l++){
     int y=H[u][l],z=H[v][l^a],e=H[w][l^c],f=(h?-1:1)*H[r][l^a^c];
     int z0=0;
     for(int m:{y+z+e+f,y-z+e-f,y+z-e-f,y-z-e+f}){
       for(int flip=0;flip<2;flip++){
       int t=(256-(flip?-m:m))/2;
       if(t>=low&&t<=high){
        int s=cap-high+t;
        if(s==288){
          int sign=(h?8:0)^(z0&1?10:0)^(z0&2?12:0)^(flip?15:0);
          candidate(1,get(i),get(j),get(k),bsign(sp,b,{t,u,l,l^a,l^c,sign}));
        }
       }
       }
       z0++;
     }
    }
   }
  }
  cerr<<"progress "<<nreps<<" wt "<<W[i].w<<" gens "<<G.size()<<" j "<<jj<<" k "<<kk<<endl;
 }
}
void totals(){
 assert(nreps==21891);
 cout<<"Covered "<<nreps<<" parameter sets by "<<section_cache::computed<<" section scans"<<endl;
 for(int m=1;m<=NCL;m++)cout<<"Class "<<m<<", records "<<tally[m]<<endl;
}
