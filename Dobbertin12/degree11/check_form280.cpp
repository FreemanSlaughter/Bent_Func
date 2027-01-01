// Classify sections of weight 280 by signed transform comparison.
#define TEN_SECTIONS
#include "check_quartic8.cpp"

using Arr=array<int,256>;
using Word=array<int,1024>;
int nreps=0;
long long checks[4];
// Walsh transforms indexed by ten-bit masks.
void walsh(Word& f){
 for(int p=1;p<1024;p*=2)for(int i=0;i<1024;i++)if(!(i&p)){
  int a=f[i], b=f[i+p];f[i]=a+b;f[i+p]=a-b;
 }
}
Word targets[4];
int pairing(int x,int y){return par((((x&341)<<1)^((x&682)>>1))&y);}

#include "model280.hpp"
struct Basis{
 int o,v[10];
};
void apply(const Word& a,Basis u,Word& f){
 int sub[1024]={u.o};
 for(int i=1;i<1024;i++)sub[i]=sub[i^lo(i)]^u.v[__builtin_ctz(i)];
 for(int i=0;i<1024;i++)f[i]=a[sub[i]];
}
Basis models[4]={
 {},
 {0,{518,19,30,55,60,256,64,128,541,544}},
 {29,{3,61,33,526,554,550,605,194,642,477}},
 {113,{119,582,98,111,77,241,375,512,876,849}}
};
void prepare(){
 for(int m=1;m<=3;m++){
   Word r,br;int w=0;
   for(int x=0;x<1024;x++){
     r[x]=1-2*q280(x);
     w+=B280(m,x);
     br[x]=r[x]*B280(m,x);
   }
   assert(w==280);
   walsh(r);walsh(br);
   for(int i=0;i<1024;i++){assert(abs(r[i])==32);br[i]=r[i]*br[i]/32;}
   bool reached[1024]={};
   for(int mask=0;mask<1024;mask++){
     int point=models[m].o;
     for(int i=0;i<10;i++)if(mask>>i&1)point^=models[m].v[i];
     assert(!reached[point]); reached[point]=true;
   }
   int mn=*min_element(br.begin(),br.end());
   assert(mn==(m==1?-76:m==2?-84:-100));
   apply(br,models[m],targets[m]);
 }
}
void verify(int,const Word& f){
 int m=0,sz=0,L[32];
 for(int i=0;i<1024;i++){
   int t=f[i];
   if(t<=-68||t==60||t==108||t==-52||t==-36){
      assert(sz<32);L[sz++]=i;
      if(t==-68)m=1;
      if(t==108)m=3;
   }
 }
 if(!m)m=2;
 auto pos=[&](int val,int n=0){
   for(int j=0;j<sz;j++)if(f[L[j]]==val&&n--==0)return L[j];
   abort();
 };
 Basis u{};
 int* v=u.v;
 if(m==1){
   int o=u.o=pos(60);
   v[0]=pos(60,1)^o;
   for(int i=0;i<4;i++)v[i+1]=pos(-76,i)^o;
   for(int i=0;i<4;i++){
     int x=pos(-52,i)^o;
     if(pairing(x,v[0])){v[5]=x;break;}
   }
   int n0=0,n1=0;
   for(int i=0;i<6;i++){
     int x=pos(-68,i)^o;
     if(pairing(x,v[1])){if(n1++<2)v[7+n1]=x;}
     else if(n0++<2)v[5+n0]=x;
   }
   assert(n0==3&&n1==3);
 }else if(m==2){
   int o=u.o=pos(-84);
   for(int i=0;i<3;i++)v[i]=pos(-84,i+1)^o;
   for(int i=0;i<4;i++)v[3+i]=pos(-76,i)^o;
   v[7]=pos(-36)^o;
   for(int i=1;i<4;i++){
     int x=pos(-36,i)^o;
     if(f[x^o^v[7]]==-20)v[8]=x;else v[9]=x;
   }
 }else{
   int o=0;for(int i=0;i<5;i++)o^=pos(108,i);u.o=o;
   for(int i=0;i<4;i++)v[2+i]=pos(-84,i)^o,v[6+i]=pos(108,i)^o;
   for(int i=0,j=0;i<4;i++){int x=pos(-100,i)^o;if(x&&j<2)v[j++]=x;}
 }
 for(int i=0;i<10;i++)for(int j=0;j<i;j++)assert(pairing(u.v[i],u.v[j])==pairing(models[m].v[i],models[m].v[j]));
 Word normalized;apply(f,u,normalized);
 if(normalized!=targets[m]){
   cerr<<"failed class "<<m<<" count "<<checks[m]<<" "<<u.o<<": ";
   for(int x:u.v)cerr<<x<<" ";cerr<<endl;
   for(int i=0;i<1024;i++)if(normalized[i]!=targets[m][i]){cerr<<"Mismatch "<<i<<" "<<normalized[i]<<" "<<targets[m][i]<<endl;break;}
   abort();
 }
 checks[m]++;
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

const int cap=280;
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
        if(s==280){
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
 for(int m=1;m<=3;m++){
   assert(checks[m]>0);
   cout<<"Class "<<m<<": "<<checks[m]<<" equivalent records"<<endl;
 }
}
