// Classify sections of weight 284 by signed transform comparison.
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


#include "model284.hpp"

struct Ref {
 int z[11],pair[10][10],v[10];
 Word f;
 void init(int id){
  Word t;int H[257]={};
  int wt=0;
  for(int i=0;i<1024;i++){
   int b=B284(id,i);
   t[i]=b*(1-2*q284(i));wt+=b;
  }
  assert(wt==284);
  walsh(t);
  for(int i=0;i<1024;i++){
   t[i]*=(1-2*q284(i));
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
  for(int i:z){cerr<<" "<<i;assert((i<=-24||i>=32)&&H[i+128]<64);}
  cerr<<endl;
 }
} models[6];
struct Match284 {
 const Word& g;
 const Ref& r;
 int sub[1024],v[10],count[257]={},pos[257][64];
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
   if(a<=-24||a>=32){
    int k=a+128;
    assert(k>=0&&k<=256&&count[k]<64);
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
void prepare(){for(int m=1;m<=5;m++)models[m].init(m);}
long tally[6];
void verify(int,const Word& f){
 auto ab=minmax_element(f.begin(),f.end());
 int lo=*ab.first,hi=*ab.second;
 int m=lo==-88?3:lo==-80?(hi==80?1:2):hi==40?4:5;
 Match284 u{f,models[m]};
 if(!u.run()){cerr<<"Mismatch "<<m<<" at "<<tally[m]<<endl;abort();}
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

const int cap=284;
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
 for(int i=0;i<(int)W.size()&&W[i].w<=62;i++)for(int j=i;j<(int)W.size()&&W[i].w+3*W[j].w<=cap;j++)
   for(int k=j;k<(int)W.size()&&W[i].w+W[j].w+2*W[k].w<=cap;k++){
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
        if(s==284){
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
void totals(){
 assert(nreps==21891);
 cout<<"Covered "<<nreps<<" parameter sets by "<<section_cache::computed<<" section scans"<<endl;
 for(int m=1;m<=5;m++)cout<<"Class "<<m<<", records "<<tally[m]<<endl;
}
